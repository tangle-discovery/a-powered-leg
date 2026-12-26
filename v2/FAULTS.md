# THE LOOK: what this leg must become, and what looks fake now

Owner of this file: the picture-maker. Sizes are mm in leg coordinates (`v2/layout.py`) and are drawing decisions ("assumed"), not measurements. **Nothing here outranks fit, strength, cooling or the build order.** If a line costs one of those, say so and keep the machine right. Nothing here has been built.

## What photographs of worn legs have in common
Looked at: photographs of people wearing the Power Knee and the Navii (Ossur's public pages) and the makers' plain pictures of both, the Utah leg with its cover off (hgnlab.mech.utah.edu/design). For looking only; none is in this repository.

1. **One dark shape.** Two metres away it is a single quiet dark form, wide under the knee, tapering without a step. Ours is a silver plank with black slabs on both sides.
2. **One jewel.** A round disc at the knee, dark in the middle, with ONE thin bright ring. The eye finds the joint at once. Nothing else outside is bright and round, except a smaller echo at the ankle.
3. **One sweeping line** splits gloss from satin, from the knee down the calf. Never two vertical seams.
4. **Trousers or shorts cover the upper part of the socket, and the foot is mostly in a shoe.** What is seen of the socket is a plain glossy carbon cone.
5. **Few marks:** one line of small pale type, one group of buttons. No label on the shin, no scattered screws.

## The language, for everybody
| | rule |
|---|---|
| silhouette | from the side, front line straight within 2 from z 470 to z 130; back line fullest at z 350 (layout), no step over 1.0 between neighbouring outer parts from z 62 to z 526 |
| three finishes | **A** blasted titanium grey anodise (`al_titan`) on the two side frames only; caps, arches and collar black satin (`al_black`). **B** black carbon, clear coat: shells, socket, foot blades. **C** black rubber: gaiter, sole. Bright metal only as a line or a ring, 0.6 to 1.5 wide |
| seams | one width everywhere: 0.8 frame to cover, 0.4 cover to cover, both edges R0.4, dark behind (cord 1.0 below the skin). A seam ends on a part line, never in the middle of a face |
| edges | outer edges of the frame: 0.6 x 45 degrees, bright. Shell edges R0.8. No outer edge sharper than 0.3 |
| screws seen from outside | countersunk, black, head 0.15 below the skin, in one row parallel to a seam at one pitch. Never a cap head standing on an outer face |
| orange | in the whole leg only what a hand touches: the brake release and a 1.0 ring at the socket valve. No heel block |
| type | one size, 3.0 capitals, pale grey, vertical, on the right frame only, centred on z 180. The data plate goes inside |

**Two finishes on one part:** the mesh file may hold `"<id>:m"`, one number per triangle, and the part's entry a list `"mats":[...]`. `v2/shoot.py` reads both. Every finish is defined once, in `renders/materials.json`, for the pictures and for the page.

## Worst five, with what to draw

### 1. Foot (owner: ankle and foot): it is a sandal tray
Now: rim walls stand 16 to 31 high round an empty middle, front corners square, a ribbed instep plate like a boot buckle, an orange block.
- **Take the rim wall away.** Keep the rim only as a rubber edge that wraps the sole plate: top edge at z 11 from x -50 to 130, rising to z 18 at the toe tip and z 15 at the heel. R2 all along the top.
- **Outline from above** (big toe at +y): heel a true half circle, R 28 about x -40; narrowest 54 wide at x 20; widest 78 at x 118; from there one curve to the big toe tip at x 185, y +12, tip radius 24 on the big-toe side, 38 on the outer side. No straight front, no corner under R 20.
- **Blades are the look.** Toe spring: visible carbon with bare cut edge from x -28 to 180, 44 wide at the clamp to 66 at the ball, 8 thick at the clamp tapering to 3 at the toe. Its curve: flat to x 20, one arc of R 60 down, one of R 90 back out, tangent to the sole plate at x 95. No straight piece between the arcs. The sums own the thickness.
- **Take `instep_guard`, `grip_film_*`, `scuff_strip_*` and `rim_mark` away**, unless you can say what goes wrong without them. The split, 4 wide to x 70 and ending in R 3, stays.
- `heel_block`: black rubber wedge, 6 high at the back to 0 at the front.
- It should slide into an ordinary shoe: everything below z 62 inside 82 wide, from x -68 to 188, and under z 55 forward of x 100.

### 2. Frame (owner: frame and covers): a bright flat plank
- Finish: see the decision below: `al_titan`, bare only at the bores.
- **Windows read as one idea.** Now four sizes, diagonals leaning at different angles, screws between. Wanted: three openings on the leg's middle line, all 34 wide, 44 high, corners R 9, lands of 9; one rib each, 5 wide, all leaning the same way (up and forward, 52 degrees), root fillets R 5. The fourth (z 212) closed, for the type. Keep them where the drives and cells are worth seeing. The sums decide the final rib width.
- **A step, not a flat sheet:** a field 1.2 deep, 5 in from the outline and 5 round each window, floor corners R 2, wall at 45 degrees, its border one smooth line.
- **Member screws** countersunk or under the caps. Today 10 dots sit on the side face in no line.
- **For the lead:** the seam follows `FR` = .60, a nearly straight vertical line. If `FR` became a curve of z, .66 at the knee, .46 at z 330, .60 at z 120, the side would read as a waisted blade and the calf shell would wrap. It moves lugs and inserts, so only if the frame is being redrawn anyway.

### 3. Covers (owner: frame and covers): a blank tube in front, a tyre tread behind
- **Front: take both long windows away** (`window_*`) and the shin label. What is left: one unbroken carbon face from z 144 to z 438 with one joint, at z 286, 0.4 wide.
- One recess at z 441 to 477 for button, light and charge port, 18 wide, corners R 9, 1.0 deep, dark floor. Keep.
- **Back: fewer, longer slots.** Now about 40 short ones. Wanted: 9 on each side, 2.4 wide, 30 long at the middle fading to 14 at both ends, 11 apart, leaning 30 degrees, only between z 290 and z 390, rims broken R 0.5. **The air flow owner sets the open area**; if more is needed make them longer, not more.
- **The top edge of the calf shell is a sudden shelf at z 438.** Let it sweep: z 436 in the middle (the push tube needs that) rising to z 474 where it meets the frame, edge rolled inwards R 3.
- `calf_strap` goes inside or away.
- Knee cap: the pad covers half of it. Pad 34 x 22, corners R 11, cells 0.6 deep.

### 4. Lower ankle (owners: ankle and foot; frame and covers): the leg stops 60 above the ground
Now bellows only in front, open at the back, then a bare silver block on six black screw heads.
- **One boot, all round:** gaiter from z 144 (flush with the shells) to a clamp ring on the ankle flange at z 66; 4 soft folds, 7 pitch, 3 deep, only between z 84 and z 118; plain above and below. At the bottom it flares forward over the front two flange screws to x 52, like the tongue of a shoe.
- It must let the ankle turn 20 degrees each way and must not touch the rod eye. If it cannot close at the back, draw a **heel guard**: a black carbon half cup on the foot side, x -62 to -30, z 60 to 108, 1.8 thick, top edge R 20, 1.5 clear of the eye through the whole swing.
- `block`: black anodised, bare at the bore. Flange screws in counterbores, heads 0.5 below.

### 5. Socket (owner: socket and knee): too many things on it
- The pale window ring and the pale lip are the brightest things in the picture. Inner socket, brim and liner: dark. One pale line at most, the liner's hem.
- One closure, not wires crossing a window: dial on the outer side, laces in covered channels, seen only where they cross the pad, 4 crossings, parallel, 9 apart.
- Rivets low on the front face: under the collar plate, or black.
- The stack from z 554 to 604 is five bright rings of different size. One stack: outer size 54 throughout, black; only the four set screws and the pyramid bright.

## Decision: the frame gets a second tone. `al_titan`, warm titanium grey

Tried on the person, same place and light, three finishes of the side frames, beside a photograph of a worn Power Knee (`TRY` in `v2/shoot.py`, `swap`): black (`al_black`), dark graphite, titanium grey (`al_titan`).
- **Black:** the leg is one dark bar. Bare edges and bores do not carry it: from two metres they are thinner than the picture can show. The sweep of the frame, the best line on the leg, is invisible.
- **Graphite:** cannot be told from black. Dropped.
- **Titanium grey: this one.** The eye reads at once what carries (grey), what covers (black carbon), where it bends (two dark discs with a bright middle). It is still quiet, about half as bright as the skin beside it. On a Monday at work it is also the better choice: dust, scratches and rubbed corners show far less on a blasted warm grey than on black, where every knock is a bright chip.

What to do (owner: frame and covers):
| part | finish |
|---|---|
| `frame_left`, `frame_right` | `mats: ["al_titan", "al_milled"]`; bare only at the bores, ring 1.2 wide. Edges and window rims no longer need to be bare: leave them grey, 0.6 x 45 degrees |
| all caps, arches, bridges, rings, shelf | stay `al_black` |
| shells, knee cap, ankle cowl | stay `carbon`; gaiter `rubber` |
| `made` in the record | milled, fine glass-bead blast, anodised titanium grey, then bores finished |

**Windows, larger, because the machine behind is worth seeing** (the sums have the last word; tell me the largest they allow): three openings, each 40 wide and 54 high, corners R 10, at one pitch of 62, on the leg's middle line; one rib 5 wide in each, all leaning the same way. If that is too weak, keep the height and give up width.
**What stands behind the windows must be lighter than the hole:** drive housings `al_bead` or `al_titan`, not black, so that a motor and a row of cells are recognised and not just darkness (owners: drives, battery).
**The sunken field's border** shows more on grey, not less: it must become one smooth line (round 2, point 3), or go.

## Round 14 (24 Dec 2026, 22:50 UTC): the seven things the judge named at full size

Judged by the picture-maker, so not a verdict: trial pictures 2880 wide of the solids of 85b6505, beside photographs. The blind judge comes after this.

| named | state | what was wrong and what was done |
|---|---|---|
| 1 release button like a checker box | **open** in the solids (`loom/lever_loop` is still a box) | shape for it lies ready with the loom's owner; the picture shows what the solids hold |
| 2 weave like tiles | cured | each bundle leaned too much and shone more than the lacquer over it. Half the lean, a third less light from the fibres: they now go dark and light as a whole tow, the lacquer's highlight runs over them |
| 3 sleeve without a stray fibre | cured | about 1,500 loose fibres 1 to 7.5 long, more at the hems, small felted balls, lint. Before, they were a fifth of a pixel wide. Hems turned over, half a millimetre proud, the seam puckers the knit (in the picture only: the solid is a plain sleeve) |
| 4 edges like clay | cured, **the picture's fault, not the solids'** | the direction of the surface was averaged over long thin triangles beside each rounding, so a rounding .5 wide was smeared over up to 10. Now each corner goes by its own face (`clear` in `v2/shoot.py`) |
| 5 screws nobody can turn | cured in socket, knee, ankle and drives (11db8aa); **open in covers** (four kinds: `cap_screw_m25`, `cover_screw`, `collar_screw`, `joint_cap_screw`) | the shank had filled the socket; owners told, with part names |
| 6 vague parts behind the window | partly | the fan and the drive can be told apart, the drive carries its plate; the upper window stays dark: black parts in a closed shin |
| 7 wear that has nothing to do with handling | cured | smears at the slot halved; now wood dust in corners and on what looks up, dust on the shoe, a few hairlines on the round caps, which touch the bench when the leg is laid down, finger marks where one takes hold |

Also: the picture has the grain and colour noise of a sensor, which it had not (it was .7 of 255 before, too little to see).
Seen by me and still there: the stand is newer than everything round it; the soft kink across the front shell at z 250 to 280 (covers).

**Stopped here on 25 Dec, 01:05 UTC.** No blind judge has seen these cures; "cured" above is the picture-maker's own eye. Found last, by the agent in charge of the figure, and **not cured**: the hero is too evenly grey. At 550 x 625, 1.1 % of its points are darker than 30 of 255 and the spread is 38; in the six photographs chosen for round 3 it is 0.8 to 51 % and 43 to 73. The grain of the ground floor is in the script but too weak to be seen.

## Round 13 (24 Dec 2026): after the judge's second round, 88 % sure "rendering"

Judged picture: `atknee` from commit 4d80efc; his words in `making/judge/round2.md`. Seen since as close-ups only, not yet as a whole picture.

1. **The release "button" was a strap drawn as a box** (`loom/lever_loop`, webbing 8 x 0.8). Shape: new solid proposed to the loom's owner, with real folds and a sewn bar tack. Weave: mine, done (`webbing` in shoot.py).
2. **Raised bright rims round every carbon strand.** Mine, done. The relief map jumped at each strand's edge and drew a rim there. The bend of a strand is now reckoned as a direction, so nothing jumps; the lacquer has a smooth surface of its own. Held beside a photograph of a lacquered mirror cover (Wikimedia Commons, "Carbon mirror cover 1", Motokoka, CC BY-SA 4.0): strands light up over part of their length there and here.
3. **Sleeve:** the seam is now a thread that goes in and out, no two stitches alike, with loose fibres on the knit. Mine, done. Still open: the folds are drawn, not solved.
4. **Edges of the pale guard "like clay":** my rounding in the picture was 1.1 mm, now 0.5. The black gap at the slot is real: a screw's counterbore looks out from under the guard's corner. Told to the covers' owner.
5. **Blank discs:** countersunk screws without a socket, a fault in `v2/kit.py`, cured (c8336e7); visible after each owner's next build.
6. **Behind the windows:** side frames stay titanium grey, so that the ribs can be read. Light on the parts behind them: open, mine.
7. **No trace of use:** open, mine, last.

Found on the way, mine, done: parts "anodised without blasting" were drawn as blasted, and "drawn as smooth faces" was read as drawn metal. Shot peening is a finish of its own now; its dimples, 0.15 mm, are assumed.
Also: floor cracks thinner and fewer, knots in the wood differ.
Stairs in every glossy reflection: neither weave nor lacquer. `v2/meshes.py` packs the surface directions in steps of half a degree; `clear()` in shoot.py reckons them anew from the shape when loading. Found and proven with the shin cover alone under striped light. The same stripes show a real soft kink in `covers/shell_fl` at z 250 to 280: told to its owner.
A few traces of use, seen in the first trial and then turned down: smears round the slot and on the cap, dust in corners and on the panes. The turned-down strength is not seen yet.

## Round 12, 24 December, 18:44 UTC: after the first blind judge

The leg alone was told apart from five photographs, 96 percent sure (`making/judge/round1.md`). Done since, seen in renders unless marked:

- **Carbon**: each part has one cloth, spread flat with least stretch (`renders/layup.py`: 0.92 to 1.11 at most); tows light up by direction, floats arch and dive, clear lacquer apart. Small bent parts 1.0 mm tows, big shells 2.0 mm; both widths assumed.
- **Sleeve**: knit, hem, swelling at the clamp. **Boot** bends with the ankle; before, carbon came through it.
- **Reflections**: windows with bars. **Stand**: boss, lock nut, set screw. **Floor**: pores, cracks, scratches, chips that lie; not yet seen at full size.
- **New scenes**: at the knee; lying on a bench, liner out, since it is worn on the stump.

Left, worst first:

1. **Person** (person): lost his own blind round; a new still is being rendered.
2. **Shin cover** (covers): edge to the side frame has a radius of only 0.3 mm and flickers; 0.8 to 1 comes with the next build. A second line beside it is not explained.
3. **Lever's window** (covers): ragged orange border.
4. **Heel spring** (foot): new shape coming. Toe and cowl window are new, not yet seen in a render.
5. **Wear** (mine): held back until a judge names it.

## Round 11, 24 December, 15:45 UTC: left leg, workshop light, first worn picture

Beside six real photographs of legs the old light was too even; now a low window from one side. Settled since round 10: all five points. Left, worst first:

1. **Rear boot floats** (person): in the first worn still his own foot hangs over the floor while the machine's heel lands.
2. **Skin and hands** (person): too smooth, one shade, fingers spread.
3. **Thigh cable** (loom): loops outside the knee head, in every view of the outer side. Its way through the knee is being drawn.
4. **Sole** (foot): edges and toe hook too hard; foam now a little lighter than the rubber.
5. **Loom in the exploded picture** (mine): laid flat, each wire at its true length, but white wires vanish before the pale wall. The order of its branches is mine, not the forming board's.

## Round 10, 24 December: the leg alone at 3840, in the workshop

The `hero` shot is now the picture meant for the judge: leg in a bench holder, workshop behind, every finish as recorded. The pictures since the grey guard came in, up to and including the first at 3840, showed the frame black by a swap of mine; its record says titanium grey. Swap dropped; it looks as good. Left, worst first:

1. **Half dome over the knee** (owner to be settled, covers or knee): rear edge beside the big cap torn, with teeth.
2. **Guard's rear edge above the ankle cap** (covers): nibbled in small waves.
3. **shell_fl** (covers): two small dents in the front edge, about 170 above the ankle axis, seen as white specks.
4. **Display** (covers or boards): a small amber square sticks out at its lower right corner.
5. **Knee cap** (covers): a faint star in the middle of the dish, from the mesh, not a mark.

## Round 9, 24 December, 14:25 UTC: guard, caps, foot redrawn

Seen from the new solids, whole and close up. The guard is right: grey, one smooth rear line, long pane, a hollow black touch guard in each circle. Settled since round 8: its points 1 to 4. Left, worst first:

1. **Loom behind the lowest pane** (loom): a loose tangle of orange wires. The new one is being drawn.
2. **Caps** (covers): the dish at the knee is hardly seen: 0.8 deep, from the inner ring inwards; outer edge broken 0.8 x 45 degrees; both M2 screws alike.
3. **Inside behind two panes** (mine): motor and screw can be recognised, but darker than one would like.
4. **Knee head** (knee): the pale flange above the black head is the last bright bare piece.
5. **Calf edge** (mine): a thin bright line down the whole calf, from the lamp behind; too even.

## Round 8, 24 December, 13:45 UTC: the real guard, the workshop

Seen: the leg with the guard as drawn in `covers` (carbon), and the same in grey; both in the hall and in the workshop. Left, worst first:

1. **Guard** (covers): it hides the knee disc and the ankle cap. Wanted: open circles round the axes, R 31 at the knee, R 23 at the ankle, unless the heat forbids it.
2. **Guard's rear edge** (covers): two lobes, z 153 to 220 and 430 to 458, look like dents. One continuous edge; at the most 4 outwards, eased over 60 of height.
3. **Guard's finish** (covers): grey, not carbon. In carbon the leg is one dark mass. If it stays a laminate, then painted.
4. **Boot's hem** (covers): hole and pointed flap at the back, over the cowl.
5. **Pane, upper third** (mine): the big lamp mirrors in it as a pale veil and hides the drive. Turn the lamp, not the pane.

The place for all worn pictures is now his workshop: the concrete hall with a bench, boards and sawdust, 2 to 3 m behind him and out of focus. The carbon cloth is laid along each part's own outline, 2.0 per tow.

## Round 7, 24 December, 12:40 UTC: one long pane

**Decided, with the lead: the guard has one clear pane, 45 x 187, corners R 12.5, middle x -12, z 240.5 to 427.5**, over all three openings of the black frame. It replaces the three windows and the round hole of rounds 5 and 6. All round it an even dark gap of 0.9, under it a black seal that shows 0.8 beyond that. Still a sketch: fixing, stiffness of so long a pane, and the air are not worked out.

Dropped: the cooling field on the shin. The front shell stays closed.

Mine, repaired: the pale frosted line along the calf was my carbon finish, not a part. The cloth's pattern now comes from the direction of the fibres (warp and weft mirror the light two ways), 2.0 per tow, one unbroken cloth per shell. The hall got the traces of its own making: tie holes, air holes, streaks, joints.

Correction to round 6: there is lettering ("R" on the knee nut, "FR-100 R" on the frame, the foot's label). I had written that there was none.

## Round 6, 24 December, 12:00 UTC: the guard's windows

**Windows: clear panes.** Tried in pictures: smoked panes, slots 7 wide, bare openings with the guard's own rib over the frame's, clear panes.
- Clear pane, 1.2 thick, set flush, gap to the guard .25 all round, corners R 12.25: **chosen**. The machine shows as through a watch glass, the black rib behind it nearly vanishes, no finger gets in. A coating against glare is assumed.
- Smoked (60 of 100 parts of light): looks calm, but the machine is gone.
- Slots: read as a loudspeaker, and nothing is recognised behind them.
- Bare openings with covered ribs: good to look at, but a finger still goes past the rib.
Not worked out: how the pane is held, whether it scratches, how warm it gets, what the closed windows do to the air.

What each picture still lacks beside photographs, worst first.

- **hero (he walks)**: 1. the wall and floor are too even, no trace of use; 2. the toe spring is one bright flat strip with no marks of its making; 3. the thigh pocket is flatter now, but its seams are thick and puckered; 4. the sock's top edge is stiff; 5. no lettering anywhere on the leg.
- **leg (alone)**: 1. no lettering, no serial number, no warning at the charging socket; 2. the calf shell's edge is a pale even line; 3. all screws stand at the same clean black; 4. loose small marks at the shin recess.
- **open (cut)**: 1. the cut faces all carry the same slanting lines; 2. threads end without a run-out; 3. grease is missing at screws and bearings.
- **apart**: 1. the ankle spring reads as a plain tube, its discs must show; 2. cables hang as stiff bundles; 3. moulded parts have no parting lines.

Being done by me: lines of turning, milling and grinding, bead-blasted skin, parting lines, grease and dust on the sole. They come from each part's own `made` record (`renders/marks.py`), not from the brush. **Asked of the owners**, because these are shapes: engraved numbers and names 0.15 to 0.2 deep where the record says "engraved"; thread run-outs and undercuts; the laser-marked label at the charging socket.

## Round 5, 24 December, 11:45 UTC: a guard over the hot frame, tried as a sketch

**If the frame needs a guard, the guard becomes the grey blade, and the frame behind it goes black.** Tried on the present solids (`SKETCH` in `v2/shoot.py`; the sketch is not a part of the leg, and neither its fixing, its strength nor its air has been worked out). It looks better than the bare frame: one plain face, no screws, no border, a thin dark shadow all round. In carbon it disappears into the rest; in grey it is the line that makes the leg.

What was drawn, on each side:
- gap 3.5 over the outline, wall 1.5; so 5.0 more on each side, at the widest about 113 across instead of 102;
- edges turned inwards 1.6, so that no thin edge shows, and an even dark gap to the shells;
- front and rear edge in one sweep: .57 of the outline's half depth at the knee, .52 at z 180 and below;
- it ends in **circles round the joints**: R 31 round the knee axis, R 23 round the ankle axis. That is what makes it part of the leg. Air goes in and out at these ends; if more is needed, widen the ring gap, do not cut slots;
- windows 45 x 53, corners R 12.5, over the frame's own 40 x 48: the frame's rib stays visible, 5 deep. A round hole R 12.5 over the pin's cover.

Asked of it: a moulded plastic, coloured through in the grey of `al_titan` (the finish would be a new one, not metal), so that a scratch does not show. The frame then `al_black`, and the rubber strips are not needed: one or the other, never both. The sums decide whether a finger that reaches a rib through a window is safe.

**The cuff** at the neck has arrived and closes the hole, but it is a box: flat sides, corners like a nut, wider at both ends than in the middle, square at the bottom, with a gap of light above the knee cap. Wanted: oval sections like the outline's (`L.P` = 2.4), one smooth curve from 80 x 78 at z 548 to the socket's own skin at z 640, tangent there, no visible top edge step over 1.0; bottom edge following the knee cap's curve 2.0 above it.

## Round 4, 24 December, 11:15 UTC: titanium frame and larger windows drawn

Seen: `stride`, `hero`, `look_back`, `cutaway`, `exploded`, three close-ups, all with one command (`renders/make.sh`) or `v2/shoot.py`. The inside, close up, now stands beside product photographs. Left, worst first:

1. **Neck** (socket and knee): the cuff of round 3 is not drawn yet; the knee head and its lever are the last big bare silver part, and they sit right there. The plate's square corners and four standing cap screws belong under the cuff.
2. **Open back of the knee** (covers, loom): from behind, the calf shell ends in a square notch with two horns, and the thigh cable hangs in a free loop 40 wide. Notch with corners R 12; the cable follows the push tube's side, held at two places.
3. **Lower side of the frame** (frame): the raised border with bends between z 100 and 230, and pairs of screws. Being changed: plain face, one rubber strip at the rear edge that covers the screws.
4. **Calf slots** (covers): two groups that lean different ways and stop at different heights read as damage. One group with one lean, lengths fading at both ends. The air flow owner may want the lower group: then the same lean and one even gap.
5. **Shin cover's face** (covers): three small loose marks (a pale dot at z 286, two at the recess). None, or one.

Mine: final pictures when the owners say their shapes are done.

## Round 3, 24 December, 10:35 UTC: clothed, titanium frame, boot

Seen: `worn` and `stride` on the clothed person, once with the bare foot and once with his second work boot on it (`shod=1`), beside the photographs. From two metres it now passes as a photograph of a real product. Worst first:

1. **The neck between knee and socket** (owner: socket and knee). For 50 of height, z 554 to 604, the limb is 54 across; the socket above is 74 wide at z 604 and 108 at z 640, the knee below 80. It is the weakest place in the silhouette. Two changes, in this order:
   - **A cuff.** One soft-touch black part (`rubber`, wall 2.5) from z 548 to z 618, clipped round the collar by hand: at z 548 it covers x -20 to 44, y +-39, R 26, in line with the knee cap below it; at z 618 x -20 to 48, y +-45, lying on the socket's end. Straight sides with a hollow of 3, not a waist. **Open at the back**, x below -20: at 120 degrees of knee bend that side comes down between the frames onto the push tube. Held by the collar, two magnets, off in one second to reach the four set screws. It turns with the thigh; test it at 0, 60 and 120 degrees.
   - **A fuller socket end:** half width 42 instead of 37 at z 604. With the cuff on, the line from knee to socket is then one curve.
2. **Knee head and lever:** still bare silver above the black disc. Black anodised, bare only at the bores. The cable's loop behind it catches the eye (loom).
3. **The calf shell's edge** (frame and covers). From the front quarter the shell stands off behind the frame like a second skin, a bright line on each side, and ends in an open edge at z 440 to 475. Flush with the frame's outer face, gap 0.8, edge turned inwards R 3, and no light through the gap (cord behind it).
4. **Frame field:** the raised border with small round islands is still a crooked outline. One smooth line, or none: with the grey finish the plain face with three windows is enough. The window insides are black: lighter housings behind them (above).
5. **Foot bolts and the bright blade:** heads 1.5 high, 13 across, black, each in a flush ring; blades `carbon_satin`.

**Boot or bare?** On the person, the boot, clearly: two boots make one man walking to work, and it is what every photograph shows. The bare foot is shown on the leg alone and when it is taken apart. Measured by the foot's owner on the scanned boot (`analysis/leg2/foot.py --boot`; the boot's inside is assumed, the scan shows only its outside): the foot goes in only without its four soles, and the limb is then **23 mm too long**. Nothing in this leg can be shortened by 23 mm yet. So the main picture shows the bare foot, and any picture with the boot says: *The boot is laid over the foot for the picture. To wear it, the limb would have to be 23 mm shorter than drawn.*

## Round 2, 24 December, 10:00 UTC: on the person, black frame, new foot, new socket

Seen in `worn`, `look_side`, `look_back`, `look_top`, `look_foot` (all in `v2/shoot.py`), next to the photographs.

The foot, the ankle shell and the socket have become the best things in the picture. What still gives it away, worst first:

1. **Calf shell (covers).** Seen from the side its slots cut the outline and look like a row of teeth; from behind about 40 slots look like a tyre. The slots must stop 9 short of the seam, so that the outline of the calf is one clean edge. Then 9 long ones a side (above). The shell also ends at z 438 in a square shelf and stands proud of the frame: flush, 0.8 seam, top edge swept.
2. **Front shell (covers).** Both windows and the white shin label are still there; they make the front read as a gadget. Take them away. The five-dot mark and the orange tab above the recess glow brighter than the knee ring: 40% of today's size, one colour.
3. **Frame field.** The line round the sunken field zigzags round every hidden screw like a jigsaw puzzle: at two metres it reads as a wavy, badly drawn edge. One smooth line, 5 in from the outline, and let the screw pads stand on the floor as separate round islands 9 across. The three windows are not on one line: the third is lower and further back than the rhythm of the first two. Same pitch, or close it.
4. **Between knee and socket (knee).** The one bright silver part left is the knee head's top plate and lever, and it is the first thing the eye meets. Black anodised, bare only at the bore of the crank pin and where the pyramid stands.
5. **Behind the ankle (covers, ankle).** From behind, z 60 to 150 is open and shows the spring drive, orange film and a loose wire. A heel guard closes it, or take the orange film inside.

Smaller: a cable makes a loop behind the knee when the knee is straight (loom: clip it to the push tube's side, or let it lie flat against the head). The socket's lace crosses the window as four bare wires: lead them under the pad's edge.

For the agent in charge of the figure: the hem of the shorts now covers the whole socket. 60 higher, so that 90 of the carbon cone shows, as in every photograph. Measured with his own matrices: at `heel_strike` the lowest point of the artificial foot is 33 above the ground, at `push_off` 4; at `mid_stance` it is right (0.6).

Mine: the person's cloth and boot (coming from `person/`), more contrast on the black, less relief in the weave.

## Round 1, the earlier crew (kept so that the start can be compared)

How each picture is made (Blender 4.2 and the Python environment on the path; module meshes in `$V2_OUT`, default `~/v2/out`, made by running each `v2/<module>.py`):

    blender -b -P v2/shoot.py -- hero         OUTDIR 700 8 35      # width px, samples, seconds allowed for the picture
    blender -b -P v2/shoot.py -- cutaway      OUTDIR 700 8 35
    blender -b -P v2/shoot.py -- exploded     OUTDIR 700 8 35
    blender -b -P v2/shoot.py -- close_knee,close_drive,close_boards,close_ankle OUTDIR 700 8 35
    python v2/shoot.py post OUTDIR/hero.png renders/v2/round1/hero.jpg     # develops the picture; the same for every shot
    POSE=1 blender -b -P v2/shoot.py -- hero OUTDIR 700 32 300             # knee bent 12 degrees, shin tipped forward 5: written, not yet looked at
    THREADS=6 is the default; NOISE=.02 and more samples for the best picture; wait your turn with: python v2/slot.py render blender ...

Judged on the round 1 hero (05:40 UTC, five samples a pixel, 4,450 pieces, eleven of twelve modules; no socket yet, neutral pose). It already reads as a photograph; these give it away first.

1. **socket: missing.** The leg ends in a bare pyramid. Nothing else changes the whole picture as much.
2. **foot: the shell is an open black tray and the leaf above it a flat grey slab.** The carbon shows neither weave nor ply lines on its cut edge, the shell has no top edge, seam or fixing, and at the toe there are small loose white pieces that look like crumbs. The orange heel block is the only toy-coloured thing in the picture: make it a thin wedge or dark rubber with an orange line.
3. **frame: the side plate is smooth where it should be milled.** Between and below the windows it is one plain bright skin. Pockets 3 mm deep with 3 mm corners, ribs round the windows, a black anodised field with bare metal only at bores and edges, and engraved numbers would carry it; now it also outshines everything else.
4. **covers: the front shell is one long blank carbon tube, the back shell a thin blade that stands off the frame.** Wanted: countersunk screws every 25 to 40 mm, a latch, the charge flap, one even 0.8 mm seam to the frame, front and back.
5. **ankle: the leg stops being a leg below the gaiter.** The outline falls from a 60 mm calf end to a thin open neck on a plate with six screw heads. Let the gaiter reach the clamp plate, or carry the frame's ear shape down over it.

Also: loose wires with bare ends in front of the knee cover (loom).

Mine to put right next: more samples, a stronger contact shadow under the foot, camera nearer once the socket is on, the bent-knee pose, and the close-ups, which have not been made with the new modules.

## After the person's second blind round (24 Dec)
Mended in shoot.py, seen in a trial of the room alone: floor with air holes of mixed size in groups, soft stains, dust in drifts, one crack that opens and closes; hard-edged patches gone (they were cells of a noise). Wall with runs, scuffs and filled places. Bench, boxes, broom, tins and curled shavings.
`BLIND=1` leaves the line DRAWN, NOT BUILT off the drive's label, for blind judges only; `renders/stamp.py` refuses to keep such a picture.
Open, with their owners: lever loop, screws without drive, kink and shoulder of the shin cover, black corner at the slot.
