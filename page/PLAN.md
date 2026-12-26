# The new page: what a stranger does, and what each part of it rests on

No instructions, no tour, no lecture. Works with a thumb and with a mouse. Nothing here has been built: said once, plainly.

## One scene, one story
1. **They walk.** A clothed person walks towards work in the workshop on the powered leg. First picture is a still render of the same frame, then the live scene takes over without a jump.
2. **Shove them.** Drag on the person, or lay something in their way. The walker computes what follows: they save themselves or they fall. The same push runs on two sound legs beside it (small, on demand). A fall is charged to the leg only when the sound body survives, and the line says which.
3. **Catch the leg.** Grab it in mid-stride: time stops, the camera comes near, the leg is in your hands.
4. **Take it apart.** Pull a piece: if it can come, it comes the way it really goes (order record, backwards). If not, the piece that holds it lights up, and one sentence says why. Never "wrong", only what is in the way. Down to the last ball.
5. **Put it back in any order.** Every step is answered from order/main.json and the mistakes files. What cannot be reached is shown as blocked by what stands before it. What can be done wrongly may be done wrongly.
6. **They walk on what you built.** order/mistakes-*.json gives each mistake its state in the walker: which moment, which torque, which fault. Undo it and the outcome turns back. A harmless mistake changes nothing, and it says so.
7. **Look closer.** A piece in the hand opens its sheet: what it does, what goes wrong without it, how it is made, where its size comes from. Five kinds go down to the atom (steel, magnet, copper and varnish, laminate, cell). In two of them (magnet, copper) a spoilt step is felt in the walk.
8. **Fit it to somebody.** Weight, trousers or shorts, warm or cool room, hour of the day: minutes until heat or battery ends the walk, and what the evening stairs get. For somebody it fails, one change can be tried and its price is shown.
9. **See what is computed.** Air through the leg, heat, stress: shown on the solids, moving where it moves, each with the measurement it was checked against and the miss.

## Afterwards a visitor can
name the next step and say why; foretell what a missing part does; change the leg for somebody it fails. Test with somebody who has not seen it.

## Sources, and nothing else
`page/build/sources.mjs` is the one table of what others make. Each source must name its commit, and nothing it was made from may have changed between that commit and the leg on the page (the rule of making/one_commit.py). A trial page leaves out what is missing and says so at its place. `node page/build.mjs --final --at COMMIT` stops instead; `--without walked` leaves one out by name.

| shown | name | comes from |
|---|---|---|
| solids, places, count of pieces | | v2/out/*.json, v2/mesh/*.npz of the named commit, made light by page/build/solids.mjs |
| order, ways out | proof | order/main.json, order/<section>.json; who proves the steps: order/proof.json |
| his walk, shoves, falls | walk | the newest walker in walker/frozen/ on this leg that has passed its gate, else the one on two sound legs, and the page says so |
| mistakes | walked | order/mistakes-<section>.json, built into the leg he walks on; what they do to the walk: walker/mistakes.json |
| pictures | pictures | renders/pictures.json and what it names |
| into the material | | making/{steel,magnet,copper,laminate,cell}.json |
| what is not known | | making/limits.json; `where` names the pieces and places at which a row is met, `until` the source with which it ends, `from` (measured, published, calculated, assumed) and `by` (script or link) say where its numbers come from |
| reasons, and how each was tested | | making/why/*.json, in the form of making/why.py |
| where we were wrong | | faults.md, its lines `- **what** how`; not with NOTYET in the final build |
| the man | | person/person.glb |
| workshop, light, film | | page/room, made from v2/shoot.py by page/build/room.sh |

No number is typed into the page.

## Nothing false
Every text of a record goes through `page/build/said.mjs`, and only what comes out of it is written into the page.
- A sentence that says why is shown only with a complete proof whose ten signs fit its words; else the line is not there. A shown one says how it was tested, and "This reason was written after the part was drawn" where that is so. How many were left out stands once, under Limits.
- A mistake can be built only if what it does is proven the same way. The others are not offered.
- A number is shown only with its class and its source or script; else its sentence is not there.
- Air, heat, minutes and the heaviest wearer are not on the page: one row under Limits says that they are not solved. The views for them lie unused in page/ui/air.js and `fitting()` in page/ui/main.js.
- Reasons that making/why.py does not list are written into `page/why.json` with a key of their own; a proof goes into making/why/ under that key.
The build prints how many reasons are shown, left out and cut, and how many texts lost their numbers. `--final` stops at a reason that did not go through the gate. `page/test/true.mjs` walks through every sheet, card and list as the visitor sees them. What it cannot see: a number written as a word ("five"), and a reason that has none of the words by which making/why.py knows one.

## Bounds
Phone of three years ago: first picture in 3 s on 4G, 30 frames a second while walking, no more than 25 MB before the leg is opened; the rest comes when asked. Laptop: 60. Text no smaller than 15 px on a phone. One accent colour, the orange of the leg. Words a carpenter uses; the number behind a word is one touch away.
Works from page/ as files without a server of our own and loads nothing from another host.
Sound off until asked. Reduced motion respected. Keyboard reaches every action.

## Proof
`page/test/farm.sh` runs all tests in a browser on the farm, on a real graphics card, 390 and 1440 wide: first sight, every mistake and its undoing, the leg fully apart and together, eighteen thousand acts by lot, the way into the material, speed. `farm.sh look` takes a picture of every state. `GPUS=0 farm.sh true wrong` needs no card. `farm.sh later` tries what is not there yet with what is: a walker on this leg, the air. Never tried: a real phone.
