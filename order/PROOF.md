# The proof of the order

Owner: the prover, who draws nothing and writes no step. Nothing here has been built; the proof is about drawn solids.

```
. ~/shop/env.sh
python order/prove.py kdrive          # one module, while you write its record. -v shows every refusal
python order/prove.py                 # the whole leg, once order/main.json exists
python order/prove.py --moving        # the finished leg bends: as far as `v2/layout.py` says (python v2/slot.py check ...)
python order/prove.py --loose         # a list, no verdict: what could still slide or fall out of the finished leg, each stiff piece pushed six ways by 1 mm
python order/tests/test_prove.py      # the program itself: [-j 3]: 6 small assemblies it must pass, 68 planted faults it must refuse
```

It reads `v2/out/*.json`, the meshes in `~/v2/out` (else `v2/mesh`) and `order/*.json`. Exit code 0 only if nothing is refused.

## What each refusal asks of you

| sort | what it means | what helps |
|---|---|---|
| record, names, missing, twice, bench | the record does not say one arrival for every piece | the row, the piece or the bench named in the line |
| mesh, unjudged | list and mesh are from different runs, or a solid is not closed | rebuild; close the solid |
| share space | more than 0.5 mm3 of overlap that no fit declares, or more than it declares | redraw. Declare it only if it is a real press, thread, weld, solder, glue, moulding or squeezed soft part |
| blocked | something is in the way, in or out. The line gives the width and depth of the bite, a point, and which of the six axes would be open | another way, another moment, another bench, or another shape |
| floats | at the end of its step the piece hangs together with nothing | what holds it goes in first, or in the same step |
| tool, hand | the tool's cylinder, the key's turn, a fingertip or a fist has no room | earlier, from another side, a longer tool if one exists |

## Stiff pieces cannot be `bent` (new on 24 December, for all owners)

What is soft is declared, not guessed from a material: `order/soft.json` names every soft kind of the leg under a reason, and each reason names the materials it speaks of. A kind that is not on the list, has no reason, or is made of another material is stiff. So a new kind is stiff until its owner puts it there. The first list was written from the materials on 24 December, without the stiff nylon shells, holders and plugs that the old rule had wrongly excused; the owners have yet to read it. A stiff piece is judged against everything stiff, and a stiff piece that arrives `bent`, `laid`, `wound`, `poured` or `soldered` is refused, unless that very process makes or fixes it in its place (varnished copper wound, carbon laid, plastic poured, chips and their legs soldered, paint and gold laid on). For the rest there are four honest ways:

1. **Straight**, with `along`. Most plugs, pins, magnets, cups and rings belong here.
2. **Beside its place, then moved**: `"offset": [x,y,z]` and `"turned": {"pivot":[..],"axis":[..],"deg":40}` say where the piece stands when it has come in; a later step `{"id":..,"bench":..,"move":"kdrive/thrust_inner ring[0]","by":[1.4,0,0],"why":".."}` or `{.., "move":[..pieces..],"pivot":[..],"axis":[..],"deg":[..one for each..],"why":".."}` takes it to its drawn place. Both ways are swept. A ball bearing is filled like this: the inner ring goes to one side; each ball comes in through the crescent, moves out into the groove and slides round; the ring is centred; the balls are spread. `fill()` in `order/tests/test_prove.py` writes such steps.
3. **It gives way by a stated amount**: `"flex": {"mm": 0.8, "how": "springs"}` in the kind's row (a circlip, a spring ring, a thin cage; at most 0.15 of its size), or `"stays bent"` (a tab, a rivet's tail; at most 0.5). The step still needs `along`: the way is swept, and only a bite up to that width passes. Each is listed with the bite it used.
4. **Balls of a closed track** (a ball nut's return): `"track": "why nobody can sweep it"` in the step. Only pieces that measure as balls. Each is listed.

A bench may be `laid` or `bent` only if at least half its pieces are soft; it is listed as a soft bench that carries stiff pieces. The headline and the table by section count all this apart: proven, way found by the program, not judged, stiff pieces excused, neighbours not tested, refused. The same table goes to `~/v2/log/proof.json`, and with `--write` to `order/proof.json`.

## Run it on the shared machine

`order/farm.sh --committed` proves the whole leg there, `order/farm.sh knee socket` only these sections. Use it instead of the queue on this computer. It freezes records, lists and meshes together, so a build that is still writing cannot spoil a run, sends them, runs steps, bend check and loose pieces side by side on 40 processors (`CPUS=16` for fewer, if the farm is full), waits, and leaves text and json in `~/v2/farm/<name>/`. `--committed` takes the last commit instead of the files as they lie here now. `--only bend` runs one of the three, `--main FILE` takes another order of the main bench. It ends with 0 only if everything asked for is proven. It writes nothing into the repository.

**The whole proof, quickest.** `order/farm.sh --apart --committed` sends it as three jobs side by side (steps, bend, loose), each with 48 processors of its own (`CPUS_APART=`), and ends with 0 only if all three do. `order/farm.sh --record RUN RUN RUN` then writes `order/proof.json`, with the commit, and the end of this file. It refuses runs that are not sealed, not whole, or not of one commit. Before the whole one, a small one goes the same way to its end: `order/farm.sh --apart --committed spring`, then `order/farm.sh --record --try RUN RUN RUN`, which reads everything and writes nothing. The whole leg is judged from a commit only. What could not be judged is written there move by move, with its reason.

**Each run is alone, and sealed.** It has a folder of its own there, named by time and process; solids, lists, records and programs lie in it, and it reads nothing outside. Every file is hashed before it is sent. The job does not start if one arrived otherwise, is missing, or a stranger lies beside them; at its end it hashes them all again, and its answers too. If anything differs, the run gives no answer. `order/tests/test_farm.sh` spoils seven things on the way and finds each. Runs before 19:40 on 24 December had the folder of their own but not the seal.

**The quick form, for owners.** `order/farm.sh --quick --committed` answers "what does my commit change?". It takes the last run of a commit made by the same version of `order/prove.py` (whole, or of the same sections), lists which kinds, steps and lines differ from it, and judges again only what those touch. Every answer is kept under the shapes, places and neighbours it was given for: where one of them changed, the question is asked anew; where none did, the answer is carried over, and the report says from which commit, how many, and which steps were looked at again. Its last line is `QUICK FORM, no proof`. Tried once against the full run of the same commit (boards, ankle drive and spring of 3740dbd, answers from 4261f3f): 24,610 of 36,960 answers carried over, 56 s instead of 156, the same refusals and the same table. The proof is the whole run, which carries over nothing.

**Finer meshes, drawn once.** A pair with a small bite is judged again with finer meshes, and for that the section's script has to draw once more. If that takes long, its owner stores them after a drawing: `python order/finer.py --store knee/flex_plate knee/head`. They go into `finer/` beside the ordinary meshes and are used only if they were drawn together with the very mesh that is judged.

The tool must now reach a screw over its whole travel: at home, half way in, and where the thread begins to bite. At the last two, fingers will do as well: thumb and finger, each 14 mm thick, on opposite sides of the head, 2 mm down its side, a fist behind them, free over 30 degrees in one go. One fingertip or tweezers do not turn a screw.

## Loose pieces

`--loose` pushes every stiff piece without a declared fit 1 mm in six ways, in steps of 0.2 mm. It is a list and no refusal, sorted for the owners by section and kind: **floats** (touches nothing within 0.05 mm, and the record names no solder, glue or press), **really loose** (touches others, but nothing in the record holds it), **no fit declared** (the record says soldered, glued, pressed .., but `fits` does not: one line for each kind settles it). The word it goes by is printed, since a word can mislead. Turning loose is not tested.

## What a step may say besides the contract

- `along` is the way the body travels IN. As a list `[[x,y,z], ...]` it gives one way for each body of the step. `along_own` gives it in each piece's own coordinates: `[0,0,-1]` for every screw made by `kit.screw`, wherever they point.
- Each piece in `add` is a body of its own and goes in the order written; a bench goes in as one stiff body. `tails: {"pieces": ["kdrive/phase_lead_1"], "because": ""}` takes soft pieces (cables, rubber, silicone, fabric, braid, film, nylon) out of the test for that step; they are counted apart.
- `held: {"until":"knee.022","by":"the hand"}`: a piece that touches nothing yet because the next steps bring what holds it (the inner ring before the balls). It must hang together once that step is done, and it is listed.
- Without `order/main.json` each module's own steps on the leg are run on a leg that holds only that module; what neighbours do to them is **not tested**, and these moves are named and not counted as proven, until the main order exists. `{"gap": ".."}` in the main order is refused until it is filled.
- `tool.along` is the way the tool travels to the screw; left out, it is the way of the piece. `tool.bore` makes it hollow (a sleeve that presses a ring). A name with "hex key" must turn 60 degrees with its short arm (`tool.arm`, else 0.35 of `l`); a "spanner" lies flat and must turn 30 degrees; anything else is a straight cylinder with a fist at its end.
- A nut that goes on to its screw: `lead` (mm for each whole turn) beside `deg`, in `turned` for where it starts and in the move that brings it home: `"turned":{"pivot":[..],"axis":[..],"deg":1080,"lead":4}`, then `{"move":"bench:ankle tube","pivot":[..],"axis":[..],"deg":-1080,"lead":4,"why":".."}`. It is tried every 4 degrees against the thread as drawn; a left-hand lead is negative.
- A captive screw: it goes in with `offset` along its axis (it stands proud), and later `{"move":["ankle/foot_screw[0]",..],"by":[0,0,-10.4],"way":"turns","tool":{..},"why":".."}` turns it home, one screw after the other. Only along its own axis (local z), only with a declared thread partner, and only the partner is let bite, as deep as a thread. Everything else is swept over the stroke. The tool must have room at both ends of the stroke, and the proud screw is in the way of whatever arrives meanwhile.
- `held` goes on until the end of the step it names, through swings and through tools taken out. A captive screw may leave its bench standing proud when its step says `held.until` a later step on the leg and that step moves this very screw; if it is not home at the end, the leg refuses it.
- `turned` and `offset` work for benches too. `{"move":"bench:knee drive","pivot":[..],"axis":[0,1,0],"deg":6}`: a bench that is in the leg swings. `{"remove":"tool:drive cradle","along":[way out]}`: a tool leaves.
- `"tools": {"drive cradle": {"solids": [{"box":[x,y,z],"at":[centre],"turn":[rx,ry,rz]},{"cylinder":[r,h],"at":[..]}], "minus":[..]}}`; it goes in with `"add":["tool:drive cradle"]`.
- `order/main.json` calls a module's own step on the leg with `{"do":"frame.040"}` or `{"do":"frame.040..frame.060"}`.

## What the test sees, and how finely

- **A straight way is judged whole, from far away to rest.** Along the way, on every ray, what comes in must lie outside what is there. There are no steps along the way to jump over a thin wall.
- Rays stand 0.01 to 0.04 mm apart, by the size of the two pieces. A struck square of 0.04 mm (small parts) to 0.17 mm (the largest) across the way, deeper than 0.03 to 0.13 mm along it, is always found. Below that lies the meshes' own error; the widest bite below the limit is printed. That error is taken from the rule in `v2/kit.py`; a part meshed coarser on purpose can be refused for its mesh, never passed for it.
- Backwards is a second test on another, turned set of rays, from the finished state in reverse. Both must agree.
- **Fits** excuse only the overlap that exists at rest, ray by ray (a screw, a pressed pin and a soft lip may come out at the far side of what they squeeze through). Right beside the overlap of a screw and its own thread a bite up to the depth of a thread (0.11 of the diameter, 0.6 mm at most) is taken for the thread and printed with its size. A thread must turn. A thread or press fit whose overlap is a solid core instead of a rim is refused: the hole is missing.
- **A move on the bench** (a turn or a slide) goes in steps as long as the gap allows, and 0.25 mm of travel while two pieces touch (0.05 for moves under 5 mm). An overlap may grow by 0.5 mm3, for small pieces by 2 % of their box, before it counts as a strike.
- **Bending** (`--moving`, or `kdrive --moving` for the pairs of one module) moves the groups of `v2/layout.py` as the drives force them (the knee drive swings 6.1 degrees back and 5.8 forward). Do not read a pass as finer than this:
  - Angles: the knee from 0 to `flex_max`, the ankle from -`pf` to `df`, read from `v2/layout.py` (113 and 20 on 24 December; steel ends the knee at 112.0), every pair of the two, not one joint at a time. The angles are divided into cells. In the middle of a cell the gap is measured; when it is wider than any corner of the piece can move within the cell (the movement to the ends of the cell, and an allowance for the bow of the path for parts up to 0.9 m from the axis), the pair is clear in the whole cell, between the tried poses too. Otherwise the cell is halved.
  - Pairs that touch or nearly touch: halving stops when nothing in the cell moves more than 0.02 mm from the tried pose, which is as close as the meshes are to the true shape. They are judged pose by pose and listed by section. Only for a pair that needs both joints to meet is it 0.2 mm; those are named one by one.
  - **Ball screws** turn while their nuts slide, 4 mm for each turn, at every pose that is tried. One way of turning (right-hand or left-hand) must clear everything stiff that meets the screw, else the screw is refused. Between two tried poses only the slide is bounded, not the turn: 0.02 mm of slide is 1.8 degrees of turn. The screw's turn against pieces that do not slide along it, its own bearings for one, is not tried.
  - Smallest bite: the overlap must grow by more than 0.1 mm3 over that in the neutral pose, or by a fiftieth of the smaller piece if that is less (0.005 mm3 at least): a wire of 0.2 mm goes right through a pin of 0.6 mm with 0.07 mm3. That is 0.01 mm deep on 10 mm2, or 0.1 mm on 1 mm2. From 0.1 to 0.5 mm3 it is listed as a light rub, and refused too. On the shared machine every pair with a bite up to 3 mm3 is judged again with meshes about eight times finer, drawn anew by the same `v2/*.py` in a copy (`order/finer.py`). What stays is real; what goes was the mesh; both are counted. The script must first draw the kind at the ordinary fineness and give exactly the mesh of `v2/out`; if it does not, the drawing has changed since, and the pair stays refused. So it does when the script fails. The report has one line for each section that was changed after its last build, `BUILD FIRST, THEN JUDGE AGAIN`: there it is not the shape that is refused. An overlap that is already there in the neutral pose is not seen here.
  - Where a pair strikes, the size and the angle are those of the tried pose, not the worst possible.
  - Pieces count with the group their own list names: a plug on a moving drive whose cable half is listed as shank shows as a strike.
  - The shroud's leaves are read from `v2/leaves.json`: each stands still until the knee reaches its number, then turns with the thigh. What takes each leaf along is an open point, and the leg is not proven, until `v2/leaves.json` names it: `"taken_by": {"covers/knee_leaf_1": "covers/slide_stud_1"}`. It must then touch the leaf (0.3 mm) from its number on.
  - What moves with a joint but not with a group is declared. A slide, under `"motions"` in the module's order file: `{"helper": {"joint":"ankle","kinds":["shoe"],"axis":[x,y,z],"table":[[-20,0],[0,0],[20,9.8]],"pushed_by":"ankle/spring_pin","squeezed":{"disc_up":[mm of each piece at full travel]},"why":".."}}`, 0 mm at 0 degrees; or in the ankle's form, `"motion"` in `v2/out/ankle.json`. It is judged against everything at every whole degree, and while it moves it may not run more than 0.3 mm ahead of what pushes it. Squeezed pieces are judged only at rest and at full travel: with the closed shapes their owner drew, or else with their shape at rest and then not against each other. In the ankle's form a small `tilt` may stand beside `side`. A thing that bends: `{"heat strap": {"joint":"ankle","kinds":["heat_strap"],"bends":true,"why":".."}}`; with `"shapes": {"file":"analysis/..npz","at":{"20":"strap_up","-20":"strap_down"}}` the shapes its owner drew (`strap_up:v` [piece, corner, xyz] in leg coordinates, `strap_up:f`) are judged at those angles against everything stiff, and nothing between. Each has its own line in the report: the motion is taken as declared, not proven.
  - Anything soft that comes close is named under "BENDS, NOT JUDGED HERE" and not judged; pieces whose mesh is not closed are named as unjudged and fail.
- **Two pieces that must touch, between a and b** (a joint's stop, a brake plate, a latch on its post, a coil's end), under `"touches"` in the module's order file: `{"a": ["knee/flex_plate", "knee/flex_screw"], "b": "knee/head", "joint": "knee", "from": 112.0, "by": 113.0, "why": "steel stop"}`. Judged with `--moving`. They must be clear up to `from` and must have met by `by`: the shapes, moved on, are then in each other by more than the smallest bite. Refused: a strike before `from`; no meeting by `by`, for each single piece of `a`.
  - `"joint"` is `knee` or `ankle`, in degrees; the clear way begins at the other end of the bend, and `by` may not lie short of the end the leg bends to. Instead of it `"along": [x,y,z]` slides `a` from its drawn place, in mm, and `"turn": {"at": [x,y,z], "axis": [x,y,z]}` turns it, right-handed, in degrees.
  - From `from` to `by` is 2 degrees or 1 mm at most, so that no strike hides in it. Before `from` a pose is tried every 0.05 mm of movement where the two are near. Inside the window everything else is judged as ever.
  - A soft piece is taken in the shape it is drawn in, and the report says so. Not seen: whether the stop is strong enough, and whether the piece really takes that way.
- **Rubber that seals or presses** (reasons with `"squeezed": true` in `order/soft.json`) is drawn in its squeezed shape. Its row in `kinds` gives the figures: `"squeezed": {"free": 2.0, "gap": 1.6, "mm": 0.4, "percent": 20, "by": "ring maker's groove table", "between": ["kdrive/gland", "kdrive/push_tube"]}`. Refused: free less gap is not mm (within 0.02), mm of free is not percent (within 1), nobody is named, or a piece does not touch both faces within 0.05 mm. Rubber without a row is listed as `MAY SEAL NOTHING`. If it is no squeezed ring at all, the row says so: `"squeezed": {"not": "a bellows, clamped at both ends"}`; that is printed as said, not tested.
  - Rubber that is drawn standing in a stiff piece all the same needs `"squeeze": {"mm": 0.2, "by": ".."}` in that fit. The drawn depth is measured, each piece by itself, and must be that within 0.05 mm or a fifth, whichever is more. More than 0.05 mm that nobody declares is refused.
  - Not seen: whether `gap` is the size of the groove as drawn, whether the rubber touches all the way round, and whether the squeeze is enough to seal or too much to slide.
- **Hooks, latches, circlips, clips, keyholes, quarter turns, bayonets** are declared under `"holds"` in the module's order file: `{"held": ["battery/latch_left"], "by": "frame/keeper", "how": "latch", "out": [-1,0,0], "spring": {"piece": "held", "pushes": [0,1,0]}}`. `held` is what would come out (pieces, or `bench:name`), `by` the kind that stops it. The held pieces are pushed that way in the finished leg. Refused: no strike within 1 mm; the holder stands less than 0.5 mm behind (the widest circle that fits into the place where they meet, the smallest of several places), unless `"reason"` says why that is enough; no word on the spring; a spring whose push of 0.2 mm does not bring the holder deeper than the same the other way. `"pushes": "inward"`, `"outward"` or `"none"` with a `why` is taken as said, not tested. What a circlip or clip stops is one line; what keeps the circlip itself in its groove is a second, or it is refused. A kind whose name sounds like a holder and that nobody declared is an open point: the leg is not proven while one stands. If it holds nothing, say so: `{"by": "battery/lead_clip_left", "nothing": "only guides the leads"}`. Not seen: whether the holder bends or slips off, a slanted tooth that is pushed aside, and how strong the spring is.
- **A spring that a step presses together** may stand under `tails` though it is stiff, but only as far as its own row lets it give: `"flex": {"mm": 3, "how": "springs", "coil": {"free": 7, "solid": 3.4}}`. How far a move presses it is measured over the whole move, along the coil's own axis (without a `coil` row along the move): the longest line on which the pressing part sweeps through the spring; for a piece that comes in and stays, by the depth of the overlap. Springs do not belong in `order/soft.json`: there they would be judged nowhere.
- **Stiff moves that give only a reason** (`soldered`, `laid`, `wound`, `bent`) are tried all the same, in every run: straight along the step's own way, or else along the six axes, past everything that is there at that moment, with the hand. Those that pass are counted in a column of their own, `way found`: proven, way found by the program. The others keep their reason and count as `not judged`. Solder, gold tracks, paint and grease come into being where they are: no way in is looked for. For a soft part a solved shape on its way in would be needed; until then it is `not judged`.
- **Solder and what is poured** have a question of their own: does the tool reach the place, at that step, past what is there then? The step names it: `"tool": {"name": "iron", "d": 12, "l": 100, "tip": {"d": 1, "l": 15}, "at": "part"}`, `tip` being the thin end. It is tried along `along`, or else from 26 sides, with a fist behind it. Those reached have a column of their own, `made there`; one not reached is refused. A step that says oven, reflow, mould or maker is counted as said, not tested. A step that says none of this and names no tool is an open point. Not seen: whether the solder flows and the joint is sound. Windings are made on the stator by winding: `not judged`, with the source in the step.
- **A soft bench that carries stiff parts**: each stiff part, with the stiff ones it touches, must have a straight way in, along the step's `along` or, if there is none, along one of the six axes; else it is refused. That tries the stiff part alone: the soft rest is not judged, nor the hand.
- **Solder** (for `--loose`): one entry for a section, `"soldered": {"mm": 0.05, "by": ".."}` in its order file, holds each piece that arrives `soldered`, but only where it really lies on metal: within that distance, over 0.005 mm2 at least. The others are listed as `SOLDERED TO NOTHING`. Whether the joint is good is not judged.
- **A piece that lies still while its bench moves** (a gaiter's rim in its slot): `"stays": {"pieces": ["kdrive/gaiter_hoop"], "because": ".."}` in the step that moves `bench:..`. It is judged as standing there, against all that moves. A soft piece that is fixed at one end and turns at the other stands under `stays` and under `tails`: it is then listed as tied back, not judged. That the piece really stays is taken as said, and listed.
- **Free pieces** (`--loose`): one piece at a time, neighbours still. It does not twist them, and does not see a pair that falls out together. Pieces in a declared press, thread, weld, solder, glue or moulding count as held.
- **The hand**: one fingertip (14 mm, for a body under 12 mm a 3 mm tweezer prong) on the trailing face, at nine places, or two on opposite sides, at twelve angles, 60 mm long, with a fist of 80 mm behind. With a straight tool: a fist behind the tool.

- **A run that lost something gives no verdict.** If a worker process is killed (a full memory), if looks asked and looks answered differ, or if a straight move was not looked at, the run ends with `NO VERDICT` and code 3. `order/farm.sh` counts a part only if it ended by itself with a verdict and left its json.

## What it does not see

- Moves counted as `not judged` (`bent`, `poured`, `soldered`, `wound`, `laid`, where the program found no way): only their reason, their overlaps at rest and what they touch. They are listed, and stiff pieces among them are named.
- Force, heat, glue, weight: "held" means touching something within 0.3 mm, not that it stays there. How a piece is held while the next goes in is not judged.
- How much metal stands round a thread. A hole that has broken out through the side of its part overlaps less, not more, and looks better here. `making/thread_wall.py` is a check of its own for that.
- Whether a thread's turns match: a screw is judged as sliding along its own axis with its thread allowed for.
- A tool on its way to the screw: only its room once it is there. The hand during a swing, the other hand, the arm, and whether an eye can see the place. No hand or tool is looked for in moves judged by reason.
- Soft pieces while they are tied back or pushed aside, and everything soft while the leg bends.
- Whether solder flowed and the joint is sound; whether a latch or clip bends or slips off, and how strong its spring is; whether a stop bears the load.
- What the record says is taken as said: that a piece "stays", that a motion runs as declared, that something is made in an oven, in a mould or by its maker, whose figures a squeeze has.
- Whether rubber is squeezed all the way round and seals; two loose pieces that fall out together; a loose piece that twists its way out.
- Whether the solids are the right solids: strength, function and look are not judged here.

<!-- results -->
## Last run: NOT PROVEN

Commit 02b5671, whole leg, on the shared machine. A drawing: nothing has been built. Written by `order/farm.sh --record` from what `order/prove.py` printed; steps, bend and loose pieces ran side by side.

### Steps

```
moves by section      proven way foundmade therenot judged   excused     first  untested   refused    pieces  refusals
socket                    55        17         0        22         9         8         0         0       103         0
knee                     117        35         0        16         2        11         0         0       170         0
kdrive                   257         3        14       130        32        19         0         0       438         0
adrive                   166         3         3       122        44        13         0         1       339         7
spring                    31        15         8        49         5         7         0         0       108         0
ankle                    137        20         0        30         2         9         0         0       184         0
foot                      33         2         2         5         0         5         0         0        41         0
battery                  383         9        11       121        10        28         0         0       534         5
boards                   729         4        42       513         5        26         0         1      1292        12
frame                     98         0         0         4         0         7         0         5       104        27
covers                   105         0         3        33         2        16         0        18       162        68
loom                     125         0         0       173         0        35         0        29       326        70
main                       0         0         0         0         0         0         0         0         0         0
all                     2236       108        83      1218       111       184         0        54      3801       189
OPEN POINT, not proven: 4 kinds hold something, by their names, and no line under 'holds' says what: loom/pclip_far, loom/pclip_long, loom/pclip_small, loom/pclip_trunk

socket, knee, kdrive, adrive, spring, ankle, foot, battery, boards, frame, covers, loom: 3994 moves: 2236 proven in and out with tool and hand; 108 more that came with a reason, way found by the program; 1224 not judged (a reason, and no way tried or none found); 111 stiff pieces excused (42 flex as far as their row says, 69 balls into a closed track); 184 first on their bench; 0 with neighbours not tested; 54 refused, 16 of them stiff pieces with a soft reason; 174 turns and slides on the bench, 6 refused
189 refusals of all sorts; widest bite below the limit 0.13 mm; 136 s
finished leg: 3801 pieces; equals v2/out, piece for piece
120403 looks asked, 120403 answered; 120280 verdicts made now, 139 s in all
```

Counted as proven: `proven` and `way found`. Everything else is not.

#### battery: 5 refusals

squeeze (4)

- covers/duct_foam_left in battery/case_back: is drawn squeezed 1.17 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in battery/case_back: is drawn squeezed 0.78 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/gaiter_bar_lip in battery/case_back: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.21
- covers/pack_strip in battery/case_front: is drawn squeezed 0.11 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.2

blocked (1)

- battery.1406: battery/balance_wire_1 slides [-70.0, 0.0, 0.0] mm: battery/case_back (beside its place) strikes covers/duct_foam_left, 41.69 mm3 after 70.00 mm; battery/case_back (beside its place) strikes covers/duct_foam_right, 31.87 mm3 after 70.00 mm

#### covers: 68 refusals

squeeze (30)

- covers/duct_foam_left in battery/case_back: is drawn squeezed 1.17 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in battery/case_back: is drawn squeezed 0.78 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/gaiter_bar_lip in battery/case_back: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.21
- covers/pack_strip in battery/case_front: is drawn squeezed 0.11 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.2
- covers/duct_foam_left in boards/bat_blade: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in boards/bat_body: is drawn squeezed 0.86 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in boards/tray: is drawn squeezed 0.22 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in boards/tray: is drawn squeezed 0.22 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/air_wall_lip in covers/shell_ca: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.87
- covers/air_wall_lip in frame/frame_left: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.07
- covers/air_wall_lip in frame/frame_right: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.07
- covers/cord_br_left in frame/frame_left: is drawn squeezed 0.34 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.19
- covers/cord_br_right in frame/frame_right: is drawn squeezed 0.34 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.19
- covers/cord_cross_low in covers/shell_fl: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.46
- covers/cord_fu_left in covers/cover_magnet: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.22
- covers/cord_fu_left in frame/frame_left: is drawn squeezed 0.11 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.2
- covers/cord_fu_right in covers/cover_magnet: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.22
- covers/cord_fu_right in frame/frame_right: is drawn squeezed 0.11 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.2
- covers/duct_foam_left in covers/fan_collar_left: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in covers/window_pane_left: is drawn squeezed 0.01 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in frame/frame_left: is drawn squeezed 0.01 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in frame/rear_wall: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in frame/ring_mid: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in covers/fan_collar_right: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in covers/window_pane_right: is drawn squeezed 0.01 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- and 5 more

share space (17)

- covers/collar_seal_left | covers/guard_left (beside its place): 88.71 mm3 (x1), not declared
- covers/collar_seal_right | covers/guard_right (beside its place): 88.71 mm3 (x1), not declared
- frame/frame_left | covers/guard_foam_left (beside its place): 71.10 mm3 (x1), not declared
- covers/shell_ca | covers/guard_foam_right (beside its place): 66.56 mm3 (x1), not declared
- covers/shell_ca | covers/guard_foam_left (beside its place): 66.55 mm3 (x1), not declared
- frame/frame_right | covers/guard_foam_right (beside its place): 54.97 mm3 (x1), not declared
- covers/fan_collar_left | covers/guard_foam_left (beside its place): 46.83 mm3 (x1), not declared
- covers/fan_collar_right | covers/guard_foam_right (beside its place): 46.83 mm3 (x1), not declared
- loom/lever_loop | covers/guard_foam_left (beside its place): 12.77 mm3 (x1), not declared
- covers/knee_guard_cap_left | covers/guard_left (beside its place): 10.19 mm3 (x1), not declared
- covers/knee_guard_cap_right | covers/guard_right (beside its place): 10.19 mm3 (x1), not declared
- covers/collar_seal_right | covers/guard_foam_right (beside its place): 4.17 mm3 (x1), not declared
- covers/collar_seal_left | covers/guard_foam_left (beside its place): 4.17 mm3 (x1), not declared
- covers/boot_back | covers/guard_foam_right (beside its place): 4.08 mm3 (x1), not declared
- covers/boot_back | covers/guard_foam_left (beside its place): 4.08 mm3 (x1), not declared
- loom/frame_seal | covers/guard_foam_left (beside its place): 2.57 mm3 (x1), not declared
- loom/lever_loop | covers/guard_left (beside its place): 2.10 mm3 (x1), not declared

stiff (5)

- covers.101b: covers/wall_foam is foam and cannot be 'laid': give it a straight way, an offset and a move, flex in its row, or track for the balls of a closed track
- covers.184b: covers/guard_foam_right is foam and cannot be 'laid': give it a straight way, an offset and a move, flex in its row, or track for the balls of a closed track
- covers.194b: covers/guard_foam_left is foam and cannot be 'laid': give it a straight way, an offset and a move, flex in its row, or track for the balls of a closed track
- covers.131: covers/door_spring[0] is steel and cannot be 'bent': give it a straight way, an offset and a move, flex in its row, or track for the balls of a closed track
- covers.134: covers/door_spring[1] is steel and cannot be 'bent': give it a straight way, an offset and a move, flex in its row, or track for the balls of a closed track

blocked (16)

- covers.182: bench:collar right along [0.0, -1.0, 0.0]: covers/window_bond_right is in the way of its covers/collar_seal_right (bite 0.22 mm wide, 0.2 deep, near [-12.4, -49.5, 424.9]) (they overlap 0.12 mm3 at rest and no fit says why); open ways: none of the six axes
- covers.189: bench:duct right along [0.0, -1.0, 0.0]: frame/frame_right is in the way of its covers/duct_foam_right (bite 1.82 mm wide, 1.9 deep, near [1.5, -47.5, 363.1]); also covers/fan_collar_right; open ways: none of the six axes
- covers.280: bench:air wall along [0.0, -1.0, 0.0]: adrive/end_cap (turned) is in the way of its covers/air_wall_lip (bite 0.30 mm wide, 41.0 deep, near [-22.5, -36.1, 251.1]); open ways: none of the six axes
- covers.192: bench:collar left along [0.0, 1.0, 0.0]: covers/window_bond_left is in the way of its covers/collar_seal_left (bite 0.26 mm wide, 0.3 deep, near [-6.5, 49.4, 377.1]) (they overlap 0.12 mm3 at rest and no fit says why); open ways: none of the six axes
- covers.199: bench:duct left along [0.0, 1.0, 0.0]: frame/frame_left is in the way of its covers/duct_foam_left (bite 0.87 mm wide, 12.0 deep, near [-27.4, 47.1, 325.8]); also loom/release_wire, covers/fan_collar_left, loom/release_sheath; open ways: none of the six axes
- covers.287: bench:gaiter bar along [-1.0, 0.0, 0.0]: covers/fan_collar_right is in the way of its covers/gaiter_bar (bite 0.57 mm wide, 12.2 deep, near [-19.4, -33.9, 421.9]); also covers/fan_collar_left, kdrive/gaiter; open ways: none of the six axes
- covers.310: bench:calf shell along [1.0, 0.0, 0.0]: foot/cowl is in the way of its covers/boot_back (bite 1.10 mm wide, 1.6 deep, near [-30.0, 29.7, 82.0]); also frame/rear_wall; open ways: none of the six axes
- covers.329: covers/knee_cap_film_right along [0.0, 1.0, 0.0]: covers/knee_guard_cap_right is in the way (bite 35.12 mm wide, 2.2 deep, near [-1.1, -52.2, 497.5]); open ways: none of the six axes
- covers.330: bench:guard right along [0.0, 1.0, 0.0]: frame/frame_right is in the way of its covers/guard_foam_right (beside its place) (bite 1.78 mm wide, 0.7 deep, near [-34.8, -43.9, 475.1]) (they overlap 54.97 mm3 at rest and no fit says why); also covers/guard_stud[3], covers/shell_ca, covers/kn
- covers.333c: covers/knee_cap_film_left along [0.0, -1.0, 0.0]: covers/knee_guard_cap_left is in the way (bite 22.75 mm wide, 2.1 deep, near [-0.0, 54.4, 502.1]); open ways: none of the six axes
- covers.334: bench:guard left along [0.0, -1.0, 0.0]: frame/frame_left is in the way of its covers/guard_foam_left (beside its place) (bite 4.51 mm wide, 0.3 deep, near [-9.4, 50.2, 459.2]) (they overlap 71.10 mm3 at rest and no fit says why); also loom/lever_loop, covers/guard_stud[1], covers/shell_
- covers.320: bench:shin cover along [-1.0, 0.0, 0.0]: foot/cowl_front is in the way of its covers/boot_front (bite 0.86 mm wide, 3.3 deep, near [18.0, -25.8, 77.2]); also boards/edge_screw[0], boards/edge_screw[4]; open ways: none of the six axes
- covers.324: bench:knee brow along [-1.0, 0.0, 0.0]: boards/edge_screw[10] is in the way of its covers/shell_br (bite 0.37 mm wide, 0.2 deep, near [23.7, -41.5, 440.3]) (they overlap 0.11 mm3 at rest and no fit says why); also boards/edge_screw[12], boards/edge_screw[11], boards/edge_screw[13]
- covers.331: bench:guard right slides [0.0, 0.0, 8.0] mm: covers/guard_right (beside its place) strikes covers/collar_seal_right, 20.74 mm3 after 2.75 mm; covers/guard_foam_right (beside its place) strikes covers/collar_seal_right, 15.84 mm3 after 3.50 mm; covers/guard_foam_right (beside its place) s
- covers.335: bench:guard left slides [0.0, 0.0, 8.0] mm: covers/guard_left (beside its place) strikes covers/collar_seal_left, 20.74 mm3 after 2.75 mm; covers/guard_foam_left (beside its place) strikes covers/collar_seal_left, 15.84 mm3 after 3.50 mm; covers/guard_foam_left (beside its place) strikes
- covers.342: bench:battery cover swings 10 degrees: covers/shell_fu (swung) strikes covers/pack_pad_left, 26.34 mm3 at 10.00 degrees; covers/shell_fu (swung) strikes covers/pack_pad_right, 26.31 mm3 at 10.00 degrees; covers/pack_strip (swung) strikes battery/case_front, 13.39 mm3 at 10.00 degrees; co

#### boards: 12 refusals

squeeze (4)

- covers/duct_foam_left in boards/bat_blade: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in boards/bat_body: is drawn squeezed 0.86 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in boards/tray: is drawn squeezed 0.22 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in boards/tray: is drawn squeezed 0.22 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3

share space (6)

- boards/v5_b | loom/v6a_plug: 7.97 mm3 (x2), not declared
- boards/v5_c | loom/v6a_plug: 1.88 mm3 (x2), not declared
- boards/v6_c | loom/v4a_plug: 0.83 mm3 (x1), not declared
- boards/n1_40b | loom/ankle_enc_3: 0.74 mm3 (x1), not declared
- boards/n1_40e | loom/ankle_enc_2: 0.59 mm3 (x1), not declared
- boards/n1_40b | loom/knee_sens_4: 0.57 mm3 (x1), not declared

blocked (2)

- boards.525: bench:boards rear along [-1.0, 0.0, 0.0]: covers/duct_foam_right is in the way of its boards/tray (bite 1.65 mm wide, 7.2 deep, near [5.2, -28.4, 271.5]); also covers/duct_foam_left
- boards.547: bench:cooling plate swings 90 degrees: boards/n1_board[1] (turned) strikes covers/air_wall_foam, 0.70 mm3 at 81.89 degrees; boards/n1_1b[13] (turned) strikes covers/air_wall_foam, 0.12 mm3 at 90.00 degrees; boards/n1_17b[1] (turned) strikes covers/air_wall_foam, 0.12 mm3 at 90.00 degrees

#### frame: 27 refusals

squeeze (13)

- covers/air_wall_lip in frame/frame_left: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.07
- covers/air_wall_lip in frame/frame_right: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.07
- covers/cord_br_left in frame/frame_left: is drawn squeezed 0.34 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.19
- covers/cord_br_right in frame/frame_right: is drawn squeezed 0.34 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.19
- covers/cord_fu_left in frame/frame_left: is drawn squeezed 0.11 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.2
- covers/cord_fu_right in frame/frame_right: is drawn squeezed 0.11 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.2
- covers/duct_foam_left in frame/frame_left: is drawn squeezed 0.01 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in frame/rear_wall: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_left in frame/ring_mid: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in frame/frame_right: is drawn squeezed 0.01 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in frame/rear_wall: is drawn squeezed 0.00 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- covers/duct_foam_right in frame/ring_mid: is drawn squeezed 0.01 mm deep, but the maker of the covers, from the drawing; pressed in no test says 0.3
- loom/lining_far in frame/frame_right: is drawn squeezed 0.40 mm deep, and nobody says how far it should be: 'squeeze' in the fit

share space (9)

- frame/frame_left | covers/guard_foam_left (beside its place): 71.10 mm3 (x1), not declared
- frame/frame_right | covers/guard_foam_right (beside its place): 54.97 mm3 (x1), not declared
- frame/frame_right | loom/load_cell_1 (turned): 12.79 mm3 (x1), not declared
- frame/frame_right | loom/load_cell_3 (turned): 12.52 mm3 (x1), not declared
- frame/frame_right | loom/load_cell_4 (turned): 12.25 mm3 (x1), not declared
- frame/frame_right | loom/load_cell_2 (turned): 12.25 mm3 (x1), not declared
- frame/frame_right | loom/pclip_far: 4.01 mm3 (x1), not declared
- frame/frame_right | adrive/motor_conn (turned): 3.85 mm3 (x1), not declared
- frame/frame_right | loom/lining_far: 1.03 mm3 (x1), not declared

blocked (5)

- frame.115: frame/member_dowel[2] along [0.0, -1.0, 0.0]: frame/frame_right is in the way (bite 0.56 mm wide, 6.5 deep, near [17.0, -44.2, 425.5]) (they overlap 0.15 mm3 at rest and no fit says why); open ways: none of the six axes
- frame.308: bench:pack shelf along [0.0, -1.0, 0.0]: covers/duct_foam_right is in the way of its frame/ring_mid (bite 3.68 mm wide, 3.8 deep, near [11.1, -34.8, 291.4]); open ways: none of the six axes
- frame.215: frame/member_dowel[0] along [0.0, 1.0, 0.0]: frame/frame_left is in the way (bite 0.61 mm wide, 6.5 deep, near [17.0, 44.2, 425.3]) (they overlap 0.17 mm3 at rest and no fit says why); open ways: none of the six axes
- frame.320: bench:left frame fitted along [0.0, -1.0, 0.0]: boards/bat_blade[0] is in the way of its covers/duct_foam_left (bite 3.34 mm wide, 11.4 deep, near [1.9, 11.3, 284.9]); also boards/bat_blade[1], frame/ring_mid, boards/bat_screw and 6 more
- frame.380: frame/rear_wall along [1.0, 0.0, 0.0]: covers/air_wall_lip is in the way (bite 2.38 mm wide, 4.6 deep, near [-54.0, -17.3, 249.5]); open ways: none of the six axes

#### loom: 70 refusals

squeeze (2)

- loom/lining_far in frame/frame_right: is drawn squeezed 0.40 mm deep, and nobody says how far it should be: 'squeeze' in the fit
- loom/lining_small in loom/pclip_small: is drawn squeezed 0.10 mm deep, and nobody says how far it should be: 'squeeze' in the fit

share space (36)

- frame/frame_right | loom/load_cell_1 (turned): 12.79 mm3 (x1), not declared
- loom/lever_loop | covers/guard_foam_left (beside its place): 12.77 mm3 (x1), not declared
- frame/frame_right | loom/load_cell_3 (turned): 12.52 mm3 (x1), not declared
- frame/frame_right | loom/load_cell_4 (turned): 12.25 mm3 (x1), not declared
- frame/frame_right | loom/load_cell_2 (turned): 12.25 mm3 (x1), not declared
- loom/am3_lid | loom/e7a_plug: 8.20 mm3 (x1), not declared
- boards/v5_b | loom/v6a_plug: 7.97 mm3 (x2), not declared
- loom/am3_plug | loom/ankle_phase_1_end_1: 6.24 mm3 (x1), not declared
- loom/am3_plug | loom/ankle_phase_2_end_1: 4.95 mm3 (x1), not declared
- frame/frame_right | loom/pclip_far: 4.01 mm3 (x1), not declared
- loom/tie_149 | loom/node_supply_plus: 3.00 mm3 (x1), not declared
- loom/frame_seal | covers/guard_foam_left (beside its place): 2.57 mm3 (x1), not declared
- loom/lever_loop | covers/guard_left (beside its place): 2.10 mm3 (x1), not declared
- loom/am3_plug | loom/ankle_phase_3_end_1: 1.92 mm3 (x1), not declared
- loom/ankle_angle_2 | adrive/motor_conn (turned): 1.90 mm3 (x1), not declared
- boards/v5_c | loom/v6a_plug: 1.88 mm3 (x2), not declared
- loom/v6a_plug | loom/knee_angle_tailb_1: 1.81 mm3 (x1), not declared
- loom/v6a_plug | loom/knee_angle_tailb_3: 1.60 mm3 (x1), not declared
- loom/tie_149 | loom/b2_plug: 1.56 mm3 (x1), not declared
- loom/v6a_plug | loom/knee_angle_tailb_2: 1.53 mm3 (x1), not declared
- loom/j3_sock | loom/knee_power_minus: 1.27 mm3 (x1), not declared
- loom/ankle_angle_1 | adrive/motor_conn (turned): 1.19 mm3 (x1), not declared
- frame/frame_right | loom/lining_far: 1.03 mm3 (x1), not declared
- loom/thigh_low_1 | loom/thigh_low_2: 0.89 mm3 (x1), not declared
- boards/v6_c | loom/v4a_plug: 0.83 mm3 (x1), not declared
- and 11 more

stiff (11)

- loom.0922: bench:cable knee motor: 'laid', but 4 of its 7 pieces are stiff (loom/m3_plug): bring it straight, soft ends as tails
- loom.092: bench:cable load cell: 'laid', but loom/lc_plug in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.091: bench:cable knee enc: 'laid', but loom/e7_plug in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.100: bench:right trunk: 'laid', but loom/pclip_far in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.100: bench:right trunk: 'laid', but loom/k4_plug in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.100: bench:right trunk: 'laid', but loom/pclip_trunk[0] in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.100: bench:right trunk: 'laid', but loom/pclip_trunk[1] in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.105: bench:cable ankle angle: 'laid', but loom/a6_plug in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.110: bench:cable thigh low: 'laid', but loom/v4a_plug[1] in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.114: bench:load cell joint, lower half: 'laid', but loom/cell_joint_sock in it is stiff and has no straight way in along any of the six axes, and the step names none
- loom.180: bench:load cell's wires: 'laid', but loom/cell_joint_plug in it is stiff and has no straight way in along any of the six axes, and the step names none

blocked (18)

- loom.009: bench:clip t1 along [0.0, 0.0, 1.0]: covers/hose_tape is in the way of its loom/pclip_trunk[2] (bite 0.87 mm wide, 108.2 deep, near [0.9, -34.1, 418.1]); open ways: (0, 1, 0), (0, -1, 0), (1, 0, 0), (-1, 0, 0)
- loom.009: bench:clip t2 along [0.0, 0.0, 1.0]: covers/hose_tape is in the way of its loom/pclip_long (bite 0.95 mm wide, 79.5 deep, near [0.5, -33.3, 389.8]); open ways: (0, 1, 0), (0, -1, 0), (1, 0, 0), (-1, 0, 0)
- loom.009: bench:clip t3 along [0.0, 0.0, 1.0]: covers/hose_tape is in the way of its loom/pclip_trunk[1] (bite 1.08 mm wide, 48.8 deep, near [0.6, -33.2, 360.0]); open ways: (0, 1, 0), (0, -1, 0), (1, 0, 0), (-1, 0, 0)
- loom.009: bench:clip t4 along [0.0, 0.0, 1.0]: covers/hose_tape is in the way of its loom/pclip_trunk[0] (bite 0.95 mm wide, 11.1 deep, near [-3.1, -35.7, 330.8]); open ways: (0, 1, 0), (0, -1, 0), (1, 0, 0), (-1, 0, 0)
- loom.2004: bench:plug trunk at main board along [-1.0, 0.0, 0.0]: boards/v5_b[0] is in the way of its loom/v6a_plug[1] (bite 0.53 mm wide, 3.0 deep, near [11.4, -18.0, 269.2]) (they overlap 7.97 mm3 at rest and no fit says why); also boards/v5_c[0]; open ways: none of the six axes
- loom.2014: bench:plug knee angle at main board along [-1.0, 0.0, 0.0]: boards/v4_b[0] is in the way of its loom/v4a_plug[0] (bite 0.05 mm wide, 2.4 deep, near [12.1, -14.0, 268.5]) (they overlap 0.25 mm3 at rest and no fit says why); open ways: none of the six axes
- loom.2024: bench:plug load cell at main board along [-1.0, 0.0, 0.0]: boards/v4_b[1] is in the way of its loom/v4a_plug[2] (bite 0.05 mm wide, 2.4 deep, near [12.1, -5.6, 268.5]) (they overlap 0.25 mm3 at rest and no fit says why); open ways: none of the six axes
- loom.2034: bench:plug brake at main board along [-1.0, 0.0, 0.0]: boards/v2_b is in the way of its loom/v2a_plug (bite 0.05 mm wide, 2.4 deep, near [12.1, 2.8, 268.5]) (they overlap 0.25 mm3 at rest and no fit says why); open ways: none of the six axes
- loom.2044: bench:plug ankle angle at main board along [-1.0, 0.0, 0.0]: loom/knee_angle_tailb_2 is in the way of its loom/v6a_plug[2] (bite 0.87 mm wide, 2.8 deep, near [14.4, -13.6, 264.3]) (they overlap 1.53 mm3 at rest and no fit says why); also loom/knee_angle_tailb_1, loom/knee_angle_tailb_3, l
- loom.2204: bench:plug trunk at knee node along [-1.0, 0.0, 0.0]: boards/v5_b[1] is in the way of its loom/v6a_plug[0] (bite 0.53 mm wide, 3.0 deep, near [23.4, -25.4, 460.6]) (they overlap 7.74 mm3 at rest and no fit says why); also boards/v5_c[1]; open ways: none of the six axes
- loom.2214: bench:plug supply at knee node along [-1.0, 0.0, 0.0]: boards/vp2_b is in the way of its loom/vp2a_plug (bite 0.05 mm wide, 0.2 deep, near [24.0, -26.1, 444.7]) (they overlap 0.03 mm3 at rest and no fit says why); open ways: none of the six axes
- loom.2306: bench:joint knee motor along [-1.0, 0.0, 0.0]: loom/knee_lead_3 is in the way of its loom/j3_sock (bite 1.98 mm wide, 8.4 deep, near [7.1, -9.2, 244.1]) (they overlap 0.00 mm3 at rest and no fit says why); also loom/knee_lead_1, loom/knee_lead_2; open ways: none of the six axes
- loom.2316: bench:joint battery along [-1.0, 0.0, 0.0]: loom/pack_plus is in the way of its loom/j2_sock (bite 2.47 mm wide, 2.3 deep, near [-1.8, 8.2, 244.2]) (they overlap 0.23 mm3 at rest and no fit says why); also loom/j3_pin[0], loom/j3_pin[1], loom/j3_pin[2] and 6 more; open ways: none of the s
- loom.2326: bench:joint knee sensor along [-1.0, 0.0, 0.0]: loom/knee_enc_1 is in the way of its loom/j8_sock (bite 0.79 mm wide, 1.4 deep, near [12.1, -4.0, 254.1]) (they overlap 0.02 mm3 at rest and no fit says why); also loom/knee_enc_2, loom/knee_enc_4, loom/knee_enc_7 and 7 more
- loom.2334: bench:ankle sensor plug along [-0.59, 0.8, 0.14]: frame/frame_right is in the way of its loom/e7a_plug (bite 2.90 mm wide, 18.8 deep, near [8.7, -19.0, 236.6]); also loom/ankle_angle_1, loom/ankle_angle_3, loom/ankle_angle_4 and 7 more; open ways: none of the six axes
- loom.2344: bench:ankle motor plug along [-0.24, 0.0, -0.97]: frame/ring_mid is in the way of its loom/am3_plug (bite 4.04 mm wide, 60.8 deep, near [3.1, -27.0, 226.3]); also covers/duct_foam_right, covers/air_wall, covers/air_wall_lip and 81 more; open ways: none of the six axes
- loom.2354: bench:plug CAN along [-1.0, 0.0, 0.0]: boards/v6_c[0] is in the way of its loom/v4a_plug[3] (bite 0.33 mm wide, 2.5 deep, near [11.4, 18.0, 263.3]) (they overlap 0.83 mm3 at rest and no fit says why); also boards/v6_b[0]; open ways: none of the six axes
- loom.111: loom/wire_nipple_low along [0.0, 1.0, 0.0]: kdrive/release_pin is in the way (bite 0.39 mm wide, 0.0 deep, near [-58.8, -5.0, 275.6]) (they overlap 0.36 mm3 at rest and no fit says why); open ways: none of the six axes

hand (3)

- loom.121: loom/am3_pin[0]: no place for tweezers (3 mm prongs) with a fist behind it; most often loom/am3_plug is in the way
- loom.121: loom/am3_pin[1]: no place for tweezers (3 mm prongs) with a fist behind it; most often loom/am3_plug is in the way
- loom.121: loom/am3_pin[2]: no place for tweezers (3 mm prongs) with a fist behind it; most often loom/am3_plug is in the way

#### adrive: 7 refusals

share space (5)

- frame/frame_right | adrive/motor_conn (turned): 3.85 mm3 (x1), not declared
- loom/ankle_angle_2 | adrive/motor_conn (turned): 1.90 mm3 (x1), not declared
- loom/ankle_angle_1 | adrive/motor_conn (turned): 1.19 mm3 (x1), not declared
- loom/ankle_angle_4 | adrive/motor_conn_screw (turned): 0.70 mm3 (x1), not declared
- loom/ankle_angle_2 | adrive/motor_conn_screw (turned): 0.51 mm3 (x1), not declared

blocked (2)

- adrive.900: bench:ankle drive along [0.0, -1.0, 0.0]: frame/frame_right is in the way of its adrive/motor_conn (turned) (bite 1.47 mm wide, 0.5 deep, near [6.8, -29.1, 220.1]) (they overlap 3.85 mm3 at rest and no fit says why)
- adrive.901: bench:ankle drive swings -14 degrees: adrive/motor_conn (turned) strikes loom/ankle_angle_4, 4.49 mm3 at -3.02 degrees; adrive/motor_conn (turned) strikes loom/ankle_angle_1, 3.60 mm3 at -6.38 degrees; adrive/motor_conn (turned) strikes loom/ankle_angle_3, 3.30 mm3 at -5.71 degrees; adri

### Not judged: every such move, and why

```
NOT JUDGED, only a reason: 1224 moves, {'poured': 14, 'laid': 434, 'bent': 51, 'wound': 39, 'soldered': 686}
  socket.011: poured, socket/distal_filler: foam is mixed and poured on the end into a collar of film as its mould, then sanded and drilled 10.7 where the four posts of the anchor go
  socket.014: laid, socket/frame: made in this place, it never comes in as a finished piece: fabric is pulled over the cast layer by layer, inside and outside of the anchor, and the resin drawn through under film; drawn as one piece
  socket.021: poured, socket/liner_gel: silicone is pressed into the mould and wets the knit
  socket.022: poured, socket/liner_cap: the gel is moulded round its rim
  socket.023: bent, socket/seal_1: soft ring stretched over the liner and bonded into its seat
  socket.024: bent, socket/seal_2: soft ring stretched over the liner and bonded into its seat
  socket.025: bent, socket/seal_3: soft ring stretched over the liner and bonded into its seat
  socket.026: bent, socket/seal_4: soft ring stretched over the liner and bonded into its seat
  socket.032: laid, socket/strain_gauge[4] and 3 more: a film as thin as paper, slid in from the ring-shaped opening below and pressed up under the beam with a bent spatula: the hub covers a part of its place
  socket.070: bent, socket/cell_oring: rubber ring rolled over the spigot into its groove
  socket.084: wound, socket/lace: a lace: threaded from side to side over the pad, its ends knotted in the spool
  socket.101: bent, socket/valve_oring: rubber ring stretched into its groove
  socket.093: laid, socket/valve_washer: carried down through the open top of the socket in the hand and then turned towards the wall: a bent way. The last 100 mm are straight and free; beyond that the opposite wall stands in the line
  covers.179c: laid, covers/window_bond_right: a bead of glue from a cartridge
  covers.181c: laid, covers/collar_seal_right: soft foam laid on by hand
  boards.375: soldered, boards/fan_solder[4] and 3 more: four points at the bottom of the channel, by iron
  boards.384: wound, boards/fan_winding[1]: thin enamelled wire wound round each pole by a needle machine
  boards.393: poured, boards/fan_rotor[1]: plastic moulded round the shaft
  covers.188b: laid, covers/duct_foam_right: soft foam laid on by hand
  ankle.032: soldered, ankle/chip_leg[0] and 23 more: set down on solder paste from the free side of the board, then through the oven
  ankle.035: soldered, ankle/sensor_contact[0] and 5 more: set down on solder paste from the free side of the board, then through the oven
  knee.161: bent, knee/sensor_oring: rubber ring stretched into its groove
  knee.151: laid, knee/sensor_pad[0] and 2 more: the gold ring is grown on the board by its maker
  knee.157: soldered, knee/connector_pin[0] and 3 more: set into solder paste by a placing machine and soldered in the oven, all in one pass
  adrive.014: wound, adrive/coil[0] and 17 more: wire is laid turn by turn through the slot's mouth; what gives: wire d .5 bends round each tooth
  adrive.015: laid, adrive/lacing and 72 more: cord sewn round the coil ends; what gives: cord d .64 bends
  adrive.016: soldered, adrive/star_ring: flexible sleeved wires bent to lie on the coil ends, ends crimped; what gives: wire bends to r 20
  adrive.021: soldered, adrive/sensor_lead[0] and 1 more: fine soft wires soldered to the sensor; what gives: the lead, soft, d under 2, bends
  adrive.033: bent, adrive/grommet: rubber, pressed through its slot from outside; what gives: its lip, .85 a side, folds
  adrive.034: bent, adrive/lead_u and 2 more: soft leads pushed in through the grommet and crimped to the splices with long pliers through the open end; what gives: the lead, soft, d under 2, bends
  adrive.035: poured, adrive/stator_resin: poured from behind under vacuum round a greased mandrel, cured in the oven, mandrel pushed out; what gives: liquid until cured
  adrive.081: bent, adrive/cap_oring: rubber, laid in the chamfer; what gives: squeezed .09 a side when closed
  adrive.077: soldered, adrive/enc_chip_leg[0] and 13 more: solder melted in the oven
  adrive.078: soldered, adrive/enc_conn_pin[0] and 6 more: soldered to the board's edge
  adrive.1085: bent, adrive/wiper: rubber, slipped over the tube's free end and snapped into its groove; what gives: folds by .5
  spring.021: laid, spring/gauge_film[0] and 3 more: glued on the posts under a clamp
  spring.023: soldered, spring/gauge_wire_red[0] and 7 more: fine wires soldered on
  spring.0242: soldered, spring/cell_pad[2] and 23 more: by its maker: printed, placed and melted in the oven before the ring is sawn in two
  spring.0245: soldered, spring/cell_pad[0] and 3 more: by its maker: printed, placed and melted in the oven before the ring is sawn in two
  spring.029: soldered, spring/cell_plug_pin[0] and 5 more: moulded in and soldered to its wires
  spring.045: bent, spring/eye_seal[0] and 1 more: rubber, snapped in; what gives: its edge folds by .5
  spring.055: laid, spring/witness: paint, brushed on
  loom.066: laid, loom/load_cell_1 and 7 more: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet. Hoses and closed sleeves were on the wires before the contacts
  kdrive.014: wound, kdrive/coil[0] and 17 more: wire is laid turn by turn through the slot's mouth by hand or needle; what gives: wire d .5 bends round each tooth
  kdrive.015: laid, kdrive/lacing and 72 more: cord sewn round the coil ends; what gives: cord d .64 bends
  kdrive.016: soldered, kdrive/star_ring: flexible sleeved wires bent to lie on the coil ends, ends crimped; what gives: wire bends to r 20
  kdrive.205: soldered, kdrive/thermistor_lead_1 and 1 more: fine soft leads soldered to the sensor, rolled up until the stator is in; what gives: the lead, soft, d under 2, bends
  kdrive.036: bent, kdrive/phase_grommet: rubber, pressed through its slot from outside; what gives: its lip, .85 a side, folds
  kdrive.037: bent, kdrive/phase_lead_1 and 2 more: soft leads threaded through the grommet and crimped to the splices; what gives: the lead, soft, d under 2, bends
  kdrive.091: bent, kdrive/rod_seal and 1 more: rubber lips folded in; what gives: its lip, .4, folds
  kdrive.094: bent, kdrive/gland_oring: rubber, laid in its groove with grease; what gives: squeezed .22 when closed
  kdrive.110: bent, kdrive/flange_oring: rubber, stretched into its groove; what gives: stretches 1.6 %, squeezed .38 by the can
  kdrive.180: bent, kdrive/brake_grommet: rubber, pressed through its slot; what gives: its lip, .85 a side, folds
  kdrive.183: bent, kdrive/brake_lead_1 and 1 more: soft leads of the coil threaded out through the grommet, then up through the bracket; what gives: the lead, soft, d under 2, bends
  kdrive.195: soldered, kdrive/chip_leg[0] and 13 more: solder melted in the oven
  kdrive.199: soldered, kdrive/encoder_lead_1 and 5 more: six soft leads soldered to the board's back and bent out through the notch; what gives: the lead, soft, d under 2, bends
  kdrive.038: bent, kdrive/phase_band[0] and 2 more: sleeves slid along the free leads
  kdrive.9041: bent, kdrive/gaiter: knitted cloth: the hem is folded over the hoop and sewn shut; what gives: the cloth
  loom.026: laid, loom/brake_lead_1 and 3 more: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet. Hoses and closed sleeves were on the wires before the contacts
  loom.028: laid, loom/tie_111: soft hose, already on the wires, is drawn to its place; open straps are pulled round
  loom.036: laid, loom/knee_enc_end_1 and 6 more: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet
  loom.136: laid, loom/knee_lead_1_end_1: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet
  loom.137: laid, loom/knee_lead_2_end_1: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet
  loom.138: laid, loom/knee_lead_3_end_1: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet
  knee.131: bent, knee/plug_oring: rubber ring stretched over the rim into its groove
  knee.132: bent, knee/plug_grommet: rubber: its thick end is folded and pulled through the hole
  covers.202: laid, covers/air_wall_lip: a slit rubber lip is pulled over the edge by hand
  covers.282: laid, covers/hose_tape: soft tape
  loom.0t11: bent, loom/lining_trunk[3]: slit rubber, pressed into the strap, both lips over its edges
  loom.0t21: bent, loom/lining_trunk[2]: slit rubber, pressed into the strap, both lips over its edges
  loom.0t31: bent, loom/lining_trunk[1]: slit rubber, pressed into the strap, both lips over its edges
  loom.0t41: bent, loom/lining_trunk[0]: slit rubber, pressed into the strap, both lips over its edges
  loom.0t51: bent, loom/lining_far: slit rubber, pressed into the strap, both lips over its edges
  loom.010: laid, loom/spine_1 and 11 more: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet
  loom.012: laid, loom/trunk_right and 2 more: soft hose drawn over the free ends of the bundle; shrunk ends after it
  loom.014: laid, loom/tie_350[0] and 7 more: open strap laid round and pulled through its own head
  loom.056: laid, loom/ankle_angle_1 and 5 more: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet. Hoses and closed sleeves were on the wires before the contacts
  covers.189c: laid, covers/window_bond_left: a bead of glue from a cartridge
  covers.191c: laid, covers/collar_seal_left: soft foam laid on by hand
  loom.0707: laid, loom/lever_loop: drawn through the slit, round the tip, then sewn
  loom.0s11: bent, loom/lining_small: slit rubber, pressed into the strap, both lips over its edges
  loom.0791: laid, loom/release_sheath and 1 more: pushed through the clip, then bent to the pegs of the board
  loom.085: laid, loom/release_wire and 1 more: the wire comes with its upper nipple pressed on: nipple into the lever's arm, wire down through adjuster and sheath; it is stiffer than the sheath is curved, so it follows. The lower end stays bare
  boards.312: soldered, boards/fan_solder[0] and 3 more: four points at the bottom of the channel, by iron
  boards.321: wound, boards/fan_winding[0]: thin enamelled wire wound round each pole by a needle machine
  boards.330: poured, boards/fan_rotor[0]: plastic moulded round the shaft
  covers.198b: laid, covers/duct_foam_left: soft foam laid on by hand
  knee.045: bent, knee/brg_shield[2]: rubber on a thin disc: its rim is squeezed over the edge and springs into the groove
  knee.046: bent, knee/brg_shield[3]: rubber on a thin disc: its rim is squeezed over the edge and springs into the groove
  knee.025: bent, knee/brg_shield[0]: rubber on a thin disc: its rim is squeezed over the edge and springs into the groove
  knee.026: bent, knee/brg_shield[1]: rubber on a thin disc: its rim is squeezed over the edge and springs into the groove
  loom.1080: laid, loom/thigh_top_1 and 11 more: on a former with the coil's shape, which holds them side by side
  loom.1081: laid, loom/thigh_band: wound round the coil's length on the former
  loom.1082: laid, loom/shaft_seal and 1 more: cast round the wires in split moulds
  loom.1083: laid, loom/thigh_tube and 1 more: soft hoses over the bare contacts
  loom.112: laid, bench:thigh cable: the upper end, four bare crimped contacts one behind the other, is drawn with a thread through the shaft's bore, the 4 mm hole and the pyramid; the rubber plug is pressed into the shaft; the lower end goes through the hole in the left frame and its rubber plug after it; a strip of tape holds the coil until the round cap pinches it. Must be there: knee head with
  knee.411: laid, knee/index_mark: painted through a stencil
  knee.417: bent, knee/endcap_oring: rubber ring rolled over the thread into its place
  frame.71: laid, frame/knee_trunnion_oring[1]: a rubber ring is stretched over the cover's rim into its groove
  frame.73: laid, frame/ankle_trunnion_oring[1]: a rubber ring is stretched over the cover's rim into its groove
  frame.77: laid, frame/knee_trunnion_oring[0]: a rubber ring is stretched over the cover's rim into its groove
  frame.79: laid, frame/ankle_trunnion_oring[0]: a rubber ring is stretched over the cover's rim into its groove
  covers.286: laid, covers/beam_foam: soft foam strip
  boards.270: laid, boards/buzz_glue: an adhesive ring, stuck on
  boards.093: laid, boards/mb_rings and 6 more: copper plated into the holes, tracks etched, mask and white ink printed: layers of the board itself, made by the board maker
  boards.096: soldered, boards/p_sot3_s[3] and 65 more: solder paste for the rear side, scraped through a steel stencil in one stroke; drawn as the finished joints it becomes in the oven; then the reflow oven
  boards.108: laid, boards/main_marks_rear: ink or foil put on the parts by their own makers: it arrives on them
  boards.111: soldered, boards/p_sot3_s[0] and 50 more: solder paste for the front side, scraped through a steel stencil in one stroke; drawn as the finished joints it becomes in the oven; then the reflow oven
  boards.117: soldered, boards/v2_c and 9 more: metal that its own maker has moulded or pressed into the body: it arrives inside the part just set, and its feet lie in the same paste; then the reflow oven
  boards.120: laid, boards/bz_t and 1 more: ink or foil put on the parts by their own makers: it arrives on them
  boards.279: laid, boards/buzz_wire_1 and 1 more: the motor's own two thin wires, bent to their pads and soldered from above through the open side of the tray
  boards.255: laid, boards/fuse_copper: copper of the board itself, etched and plated through
  covers.283: laid, covers/tray_strip: soft foam strip
  loom.1524: laid, loom/knee_lead_1 and 9 more: drawn round the outside of the tray through its notch, ends hanging out in front. Must be there: main board. Must not be there yet: stages with their cooling plate
  loom.2006: laid, loom/spine_tailb_1 and 5 more: this stretch was tied back along the frame, clear of the way of the board; where it waited is not drawn. It lies in the room in front of the board's lower edge
  loom.2016: laid, loom/knee_angle_tailb_1 and 3 more: this stretch was tied back along the frame, clear of the way of the board; where it waited is not drawn. It lies in the room in front of the board's lower edge
  loom.2026: laid, loom/load_cell_taila_1 and 3 more: this stretch was tied back along the frame, clear of the way of the board; where it waited is not drawn. It lies in the room in front of the board's lower edge
  loom.2036: laid, loom/brake_lead_tailb_1 and 1 more: this stretch was tied back along the frame, clear of the way of the board; where it waited is not drawn. It lies in the room in front of the board's lower edge
  loom.2046: laid, loom/ankle_angle_taila_1 and 5 more: this stretch was tied back along the frame, clear of the way of the board; where it waited is not drawn. It lies in the room in front of the board's lower edge
  loom.106: laid, loom/pack_plus and 1 more: crimped into the barrels of the pack's socket on its bench, led round the tray's left side, ends hanging out in front. Must not be there yet: stages with their cooling plate
  boards.156: laid, boards/kp_rings and 4 more: copper plated into the holes, tracks etched, mask and white ink printed: layers of the board itself, made by the board maker
  boards.159: soldered, boards/p_sot3_s[5] and 13 more: solder paste for the front side, scraped through a steel stencil in one stroke; drawn as the finished joints it becomes in the oven; then the reflow oven
  boards.168: laid, boards/power_marks_front: ink or foil put on the parts by their own makers: it arrives on them
  boards.132: laid, boards/kn_rings and 4 more: copper plated into the holes, tracks etched, mask and white ink printed: layers of the board itself, made by the board maker
  boards.135: soldered, boards/p_sot3_s[4] and 23 more: solder paste for the front side, scraped through a steel stencil in one stroke; drawn as the finished joints it becomes in the oven; then the reflow oven
  boards.141: soldered, boards/v4_c[4] and 2 more: metal that its own maker has moulded or pressed into the body: it arrives inside the part just set, and its feet lie in the same paste; then the reflow oven
  boards.144: laid, boards/node_marks_front: ink or foil put on the parts by their own makers: it arrives on them
  loom.2206: laid, loom/spine_taila_1 and 5 more: this stretch was tied back along the frame, clear of the way of the board; where it waited is not drawn. It lies in the room in front of the board's lower edge
  loom.2216: laid, loom/node_supply_plus_tailb_1 and 1 more: this stretch was tied back along the frame, clear of the way of the board; where it waited is not drawn. It lies in the room in front of the board's lower edge
  covers.285: laid, covers/air_wall_foam: soft foam with a slit to each cable
  boards.060: laid, boards/plate_pad[0] and 1 more: two soft pads, laid where the six transistors of each drive will press
  boards.006: laid, boards/n1_pads[0] and 2 more: copper plated into the holes, tracks etched, mask and white ink printed: layers of the board itself, made by the board maker
  boards.009: soldered, boards/n1_29s[18] and 95 more: solder paste for the rear side, scraped through a steel stencil in one stroke; drawn as the finished joints it becomes in the oven; then the reflow oven
  boards.018: soldered, boards/n1_29s[0] and 52 more: solder paste for the front side, scraped through a steel stencil in one stroke; drawn as the finished joints it becomes in the oven; then the reflow oven
  boards.027: laid, boards/n1_pads[1] and 2 more: copper plated into the holes, tracks etched, mask and white ink printed: layers of the board itself, made by the board maker
  boards.030: soldered, boards/n1_29s[19] and 95 more: solder paste for the rear side, scraped through a steel stencil in one stroke; drawn as the finished joints it becomes in the oven; then the reflow oven
  boards.039: soldered, boards/n1_29s[1] and 52 more: solder paste for the front side, scraped through a steel stencil in one stroke; drawn as the finished joints it becomes in the oven; then the reflow oven
  boards.081: laid, boards/plate_seal: foam strips with their own glue, pressed on the plate's rim; drawn pressed together, as they lie in the leg
  covers.281: laid, covers/plate_strip: soft foam strip
  loom.2360: laid, loom/ankle_phase_1 and 37 more: every plug and joint is closed with the plate held 45 mm in front of the leg; then the plate goes home and the leads fold into the room behind it. How they fold is not judged, and it is no longer the way: a fixed terminal strip on the frame will take its place. Must not be there yet: covers
  loom.046: laid, loom/thigh_low_1 and 3 more: flat on the harness board, a 1:1 drawing with pegs at every bend; the leg is not there yet. Hoses and closed sleeves were on the wires before the contacts
  loom.048: laid, loom/thigh_low_sleeve1: soft hose, already on the wires, is drawn to its place; open straps are pulled round
  foot.030: laid, foot/top_ply_long: real layers of cloth laid one on another in the mould, long and cross in turn, then cured as one piece; they never come apart
  foot.021: poured, foot/heel_spring: liquid polyurethane poured into the closed mould between both steel ends and cured there
  foot.023: bent, foot/grade_ring: rubber ring stretched over the buffer into its groove
  foot.010: laid, foot/foot_ply_long: real layers of cloth laid one on another in the mould, long and cross in turn, then cured as one piece; they never come apart
  foot.044: laid, foot/label: ink printed on the finished blade
  covers.100: poured, covers/shell_ca and 1 more: moulded together
  covers.102: laid, covers/cord_ca_left and 1 more: a soft cord is pressed into its groove by hand along its whole length
  covers.104: bent, covers/boot_back: soft rubber stretched round the shell's lower edge
  covers.185: laid, covers/pane_bond_right: a bead of glue from a cartridge
  covers.195: laid, covers/pane_bond_left: a bead of glue from a cartridge
  covers.112: laid, covers/cord_fl_left and 2 more: a soft cord is pressed into its groove by hand along its whole length
  covers.114: bent, covers/boot_front: soft rubber stretched round the shell's lower edge
  covers.170: poured, covers/knee_cap and 2 more: moulded together
  covers.154: laid, covers/charge_gasket: soft foam ring glued on
  covers.155: laid, covers/panel_gasket: a soft cord is pressed into its groove by hand along its whole length
  covers.163: laid, covers/cord_br_left and 1 more: a soft cord is pressed into its groove by hand along its whole length
  covers.288: laid, covers/pack_pad_left and 1 more: soft foam with a slit to each cable
  battery.1255: laid, battery/case_gasket: soft cord laid in the seam
  battery.810: soldered, battery/weld_spots[0] and 3 more: spot welds: metal of the strip itself, melted for some milliseconds between two copper tips of 3 mm that stand in the open dish; the slot in the strip sends the current down through the cell's end. Heat stays in the strip; a soldering iron would cook the seal
  battery.870: soldered, battery/weld_spots[4] and 3 more: spot welds: metal of the strip itself, melted for some milliseconds between two copper tips of 3 mm that stand in the open dish; the slot in the strip sends the current down through the cell's end. Heat stays in the strip; a soldering iron would cook the seal
  battery.965: laid, battery/balance_wire_1 and 9 more: soft wires, crimped and clicked into the plug one after the other
  battery.1040: laid, battery/lead_out and 2 more: soft leads, soldered to the contacts beforehand
  battery.1050: laid, battery/lead_fuse and 1 more: thick soft leads, bent by hand along the corners; ends soldered to the end tabs before they are laid
  battery.1055: soldered, battery/lead_end[0] and 1 more: the bared ends of the two red leads lie in the blocks' open cups and are filled with solder from outside
  battery.1150: laid, battery/board_sheet: thin mica, laid on the cells' rear and held with two dots of glue
  battery.1080: laid, battery/test_point[0] and 4 more: copper of the board itself
  battery.1085: laid, battery/board_print: ink, printed by the board maker
  battery.1090: soldered, battery/fet_legs[0] and 70 more: solder paste, scraped through a steel stencil: one print for the whole side; then every joint is looked at by a camera for height; then the reflow oven
  battery.1190: laid, battery/flex: foil soldered to the light board's edge; it is soft, is led over the top afterwards, its other end pushed up into the socket on the protection board
  battery.1330: laid, battery/foam_low[0] and 3 more: soft pads stuck to floor and holder
  battery.1340: poured, battery/fuse_body: the fuse is bought: its maker moulds the clear body in two halves round the strip and welds them
  battery.1280: bent, battery/button: soft rubber, pulled through its hole from outside until its collar sits
  battery.1290: soldered, battery/case_insert[0] and 7 more: melted into the bosses with a hot tip, from the outer side; the plastic flows into the insert's waist, so no straight way can be swept
  battery.1305: laid, battery/label: printed foil, stuck on
  battery.1385: laid, battery/pull_tab: soft strap laid on the top
  covers.121: laid, covers/pack_strip: a soft strip is laid on by hand
  covers.128: laid, covers/cord_fu_left and 1 more: a soft cord is pressed into its groove by hand along its whole length
  socket.302: laid, socket/set_paint[0] and 3 more: wet paint, drawn with the nozzle across screw and collar
  loom.172: laid, loom/cell_lead_1 and 4 more: on the open load cell, before it goes into the socket
  socket.310: bent, socket/cuff: a knitted tube: it was pushed up over the socket before the socket went on, and is now pulled down over the collar like the leg of a sock
  foot.051: poured, foot/midsole: foam poured into the closed mould round the plate and its posts
  foot.052: bent, foot/outsole: the rubber hook over the toes, 2.4 thick, is folded back while the foam goes in, then let go
  socket.095: bent, bench:socket liner: soft: it is pushed down past the narrower brim and spreads again; the wearer does this with the liner on the stump
  kdrive.220: bent, bench:knee gaiter: pulled over the rod end and the gland; only its bead, a hem with a rubber cord, gives: from 32 to 38 across (18 %) over the gland and the ribs, the rim with its hoop stays round and goes past with room
  loom.090: laid, bench:cable brake lead: plug pushed straight down into the drive's socket on the bench, tail tied back to the push tube. Must not be there yet: the right frame
  loom.071: laid, bench:release lever: its arm is tilted in through the window, then swung level: a short curved way; the pin must not yet be there
  loom.080: laid, bench:release sheath: upper end pushed into the adjuster from below, then laid along the inside of the frame until the foot of each clip stands on its insert; the lower end stays free until step 12. The knee drive must not be there: it closes the way between can and frame
  covers.153d: laid, bench:touch film: a film with glue on its back; its tail is bent through the slot
  of these: 688 come into being where they are (solder, gold, paint, grease, resin), 471 are soft, 6 are soft benches with stiff parts, 59 are STIFF AND HAVE NO STRAIGHT WAY: each needs a way, or a reason that a visitor can read
    adrive: adrive/coil x18, wound, adrive.014: wire is laid turn by turn through the slot's mouth; what gives: wire d .5 bends round each tooth
    battery: battery/case_insert x8, soldered, battery.1290: melted into the bosses with a hot tip, from the outer side; the plastic flows into the insert's waist, so no straight way can be swept
    battery: battery/lead_end x2, soldered, battery.1055: the bared ends of the two red leads lie in the blocks' open cups and are filled with solder from outside
    battery: battery/weld_spots x4, soldered, battery.810: spot welds: metal of the strip itself, melted for some milliseconds between two copper tips of 3 mm that stand in the open dish; the slot in the strip sends the current down through the cell's end. Heat stays in the strip; a soldering iron would cook the seal
    battery: battery/weld_spots x4, soldered, battery.870: spot welds: metal of the strip itself, melted for some milliseconds between two copper tips of 3 mm that stand in the open dish; the slot in the strip sends the current down through the cell's end. Heat stays in the strip; a soldering iron would cook the seal
    boards: boards/fan_winding x1, wound, boards.321: thin enamelled wire wound round each pole by a needle machine
    boards: boards/fan_winding x1, wound, boards.384: thin enamelled wire wound round each pole by a needle machine
    foot: foot/foot_ply_long x1, laid, foot.010: real layers of cloth laid one on another in the mould, long and cross in turn, then cured as one piece; they never come apart
    foot: foot/top_ply_long x1, laid, foot.030: real layers of cloth laid one on another in the mould, long and cross in turn, then cured as one piece; they never come apart
    kdrive: kdrive/coil x18, wound, kdrive.014: wire is laid turn by turn through the slot's mouth by hand or needle; what gives: wire d .5 bends round each tooth
    socket: socket/frame x1, laid, socket.014: made in this place, it never comes in as a finished piece: fabric is pulled over the cast layer by layer, inside and outside of the anchor, and the resin drawn through under film; drawn as one piece
  of these, 6 soft benches that carry stiff pieces: socket.095 bench:socket liner, kdrive.220 bench:knee gaiter, loom.090 bench:cable brake lead, loom.071 bench:release lever, loom.080 bench:release sheath, covers.153d bench:touch film
```

### Bending

```
Bending, knee 0 to 113 and ankle -20 to 20, every pair of the two angles: 1421 stiff pairs could touch somewhere and were tried as solids; 0 kinds of clash, 0 of them light rubs (0.1 to 0.5 mm3); 165 pairs stay in touch and were judged pose by pose, nowhere more than 0.02 mm of movement from a tried pose, which is as close as the meshes are to the true shape; 0 pairs with both joints in them only every 0.4 mm; the others are clear throughout; 0 unjudged (open mesh); 1040 pairs of kinds with something soft in them, not judged; 117 s
  no strike
BENDS, NOT JUDGED HERE: 168 soft kinds that come close to something moving: adrive/cap_oring, adrive/grommet, adrive/label, adrive/lead_u, adrive/lead_v, adrive/lead_w, adrive/slot_liner, adrive/stop_ring, adrive/wiper, ankle/quiet_ring, boards/plate_seal, covers/air_wall_foam, covers/air_wall_lip, covers/boot_back, covers/boot_front, covers/collar_seal_left, covers/collar_seal_right, covers/duct_foam_left, covers/duct_foam_right, covers/hose_tape, covers/knee_pad, covers/wiper_1, covers/wiper_2, covers/wiper_3, covers/wiper_cap, frame/ankle_trunnion_oring, frame/knee_seal, kdrive/brake_lead_1, kdrive/brake_lead_2, kdrive/encoder_lead_1, kdrive/encoder_lead_2, kdrive/encoder_lead_3, kdrive/encoder_lead_4, kdrive/encoder_lead_5, kdrive/encoder_lead_6, kdrive/gaiter, kdrive/gland_oring, kdrive/label, kdrive/lacing, kdrive/phase_band, kdrive/phase_lead_1, kdrive/phase_lead_2, kdrive/phase_lead_3, kdrive/rod_seal, kdrive/slot_liner, kdrive/wiper, knee/brg_shield, knee/endcap_oring, knee/extension_bumper, knee/flexion_bumper, knee/sensor_oring, loom/ankle_angle_1, loom/ankle_angle_2, loom/ankle_angle_3, loom/ankle_angle_4, loom/ankle_angle_5, loom/ankle_angle_6, loom/ankle_angle_taila_1, loom/ankle_angle_taila_2, loom/ankle_angle_taila_3, loom/ankle_angle_taila_4, loom/ankle_can_1, loom/ankle_can_2, loom/ankle_enc_1, loom/ankle_enc_2, loom/ankle_enc_3, loom/ankle_enc_4, loom/ankle_enc_5, loom/ankle_enc_6, loom/ankle_enc_end_1, loom/ankle_enc_end_2, loom/ankle_enc_end_3, loom/ankle_enc_end_4, loom/ankle_enc_end_5, loom/ankle_enc_end_6, loom/ankle_phase_1, loom/ankle_phase_1_end_1, loom/ankle_phase_2, loom/ankle_phase_2_end_1, loom/ankle_phase_3, loom/ankle_phase_3_end_1, loom/ankle_power_minus, loom/ankle_power_plus, loom/ankle_winding, loom/ankle_winding_end_1, loom/brake_lead_1, loom/brake_lead_2, loom/brake_lead_end_1, loom/brake_lead_end_2, loom/knee_angle_2, loom/knee_angle_3, loom/knee_angle_4, loom/knee_can_1, loom/knee_can_2, loom/knee_enc_1, loom/knee_enc_2, loom/knee_enc_3, loom/knee_enc_4, loom/knee_enc_5, loom/knee_enc_6, loom/knee_enc_7, loom/knee_enc_end_1, loom/knee_enc_end_2, loom/knee_enc_end_3, loom/knee_enc_end_4, loom/knee_enc_end_5, loom/knee_enc_end_6, loom/knee_enc_end_7, loom/knee_lead_1, loom/knee_lead_1_end_1, loom/knee_lead_2, loom/knee_lead_2_end_1, loom/knee_lead_3, loom/knee_lead_3_end_1, loom/knee_phase_1, loom/knee_phase_2, loom/knee_phase_3, loom/knee_power_minus, loom/knee_power_plus, loom/knee_winding, loom/lining_far, loom/load_cell_1, loom/load_cell_2, loom/load_cell_3, loom/load_cell_4, loom/load_cell_end_1, loom/load_cell_end_2, loom/load_cell_end_3, loom/load_cell_end_4, loom/load_cell_taila_2, loom/node_supply_minus, loom/node_supply_plus, loom/pack_minus, loom/pack_plus, loom/release_sheath, loom/release_sheath_end_1, loom/release_wire, loom/release_wire_end_1, loom/spine_1, loom/spine_2, loom/spine_3, loom/spine_5, loom/thigh_1, loom/thigh_2, loom/thigh_3, loom/thigh_4, loom/thigh_band, loom/thigh_low_1, loom/thigh_low_2, loom/thigh_low_3, loom/thigh_low_4, loom/thigh_low_sleeve1, loom/thigh_out_1, loom/thigh_out_2, loom/thigh_top_1, loom/thigh_top_2, loom/thigh_top_3, loom/thigh_top_4, loom/tie_111, loom/tie_149, loom/tie_350, loom/trunk_end_1, loom/trunk_right, socket/cuff, spring/eye_seal, spring/gauge_film, spring/gauge_wire_black, spring/gauge_wire_red
```

### Free to slide or fall out at the end (a list, not a refusal)

```
FREE TO MOVE 1 mm in the finished leg (a list for the owners, no part of the verdict): 218 of 3243 stiff pieces, 66 kinds; 2268 more are held by a declared press, thread, weld, solder, glue or moulding, 30 lie on metal they are soldered to; 32 s
pieces by section     floats  really loose    no fit
adrive                     0             0         1
ankle                      0             2         1
covers                     2            11         7
foot                       0             2         2
frame                      0            22         6
knee                       0             1        69
loom                       0             0        68
socket                     0             2        22
FLOATS: pieces of these kinds touch nothing within 0.05 mm, and the record names no solder, glue, weld or press: covers, 2 pieces of 1 kinds
  covers/charge_door x2: free 1 of 6 ways, 2 touch nothing; 
REALLY LOOSE: it touches others, but nothing in the record holds it: ankle, 2 pieces of 2 kinds
  ankle/disc_down x1: free 2 of 6 ways, touches ankle/stop_washer, ankle/disc_up
  ankle/disc_up x1: free 4 of 6 ways, touches ankle/disc_down
  ..: covers, 11 pieces of 7 kinds
```
