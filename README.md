# A powered leg, in pieces

**[Take it apart in your browser](https://disco.tangle.tools/posts/f8b088de6def86047792a5ea22b75769)**

![A man walking on the leg, seen from the side; the leg is in front, its heel about to touch the floor](renders/hero.jpg)
*A rendering of our own solids on an invented man. Not a photograph.*

![The same leg cut open along its middle](renders/open.jpg)
*The same leg cut open. Above, the knee's motor with its brake and ball screw, the battery in front of it; below, the ankle's motor and the spring that helps it; at the bottom the carbon blades of the foot.*

An artificial leg for somebody who has lost theirs above the knee, with a motor at the knee and another at the ankle. It is drawn down to the last ball in the last bearing: 3,801 pieces of 1,193 kinds. You can take it apart on a page in your browser and put it together again.

**Nothing here has been built.** Nobody has worn it or tested it. Do not build it for a person to stand on. On the page every number says where it comes from: published, measured by others, calculated or assumed.

*Where we could not solve something it says "not solved" and gives the number we have. Sentences that gave a reason nobody had tested were taken out before this was published; `python making/why.py` counts them.*

## What is wrong with it

Worst first. `making/limits.json` holds the long list, which the page shows under "Limits"; `faults.md` tells what we got wrong and mended.

- **By our last strength sum it would not hold its wearer.** The two side frames were solved once with all that stands between them, on one mesh. The ankle's steel bar pushes through a window in each frame. Under the strength standard's single test push on the forefoot 914 megapascals stand at a window's corner, and the aluminium gives way at 435 (`analysis/leg2/frame_final.json`). Part of that is the model's doing, because it glues the bar into its windows; how much, we do not know. In the same sum the bar has 0.88 times the strength it needs and the bridge on it 0.89. In a second sum, of these two alone, where nothing is glued, the bridge bends for good in its heaviest single load and holds. At eleven more places a single point is over the limit, and one mesh cannot say whether that point is real.
- **We cannot show that a man walks on it.** A computed man, taught on this leg, kept his feet in 97 of 100 practice trips over a block. That is practice: the test we wrote down beforehand was never run, so it has passed nothing. It is the walk in the film `renders/walk.mp4`. The man on the page walks on two sound legs and passed his own test on them (40 of 40 trips on two sound legs); the leg only moves along with him. Both live in a flat world: they cannot fall sideways, step aside or hold on to a rail (`walker/README.md`).
- **We have not proven that it goes together.** A program puts it together and takes it apart on the drawn solids, piece by piece, with the tool and the hand. In the run over the leg as drawn here 2,236 of 3,994 moves were proven in and out; 54 moves were refused and 1,218 could not be judged (`order/proof.json`; every refusal by name in `order/PROOF.md`). Most refusals are places where new foam, air ducts, cables and plugs do not get past their neighbours. The worst: our checker refuses the ankle drive with its motor plug on. The same checker also refuses 74 of 87 moves of a real robot arm that people build at home (SO-101), so a refusal is no proof. While knee and ankle bend, nothing is in the way.
- **How warm it gets, and for how long and for whom it can be walked on, is not solved.** Our fast air program loses far too much pressure in narrow gaps: 40 times the speed's own pressure on the coarse cells we used, about 2 on finer ones. Our careful one did not settle. So we took back every figure for cooling air, minutes and the wearer's weight.
- **It is not for a heavy man.** On stairs a man of 100 kg asks 121 newton metres of the knee, and by our sums its motor gives about 100 (`analysis/leg2/drive.json`).
- **Our sums miss what others measured, and we know by how much.** An hour at 8 A heats one published motor by 68 degrees over the room by our sum, 78 measured; the same motor in a housing by 89 by our sum, 72 measured. A published knee with our size of motor takes 8.4 joules a stride by our sum, 14.3 measured.
- **Its strength is computed in pieces, and not everywhere.** Knee, ankle, blades and screws were each solved by themselves, partly on assumed steels. The knee's head and the socket's wall have no answer at all. Where the upper blade leaves its clamp the stress still grows with every finer mesh, so no safety is claimed there. The strength standard, ISO 10328, was never read; its loads come from open papers.
- **Its programs are not written.** What the leg must do when a sensor fails or the battery dies is worked out on paper (`analysis/leg2/states.json`). No program does it.
- **With a dead battery** the brake holds the knee and nothing lifts the toes. A hand release for the brake is drawn. Nobody has tried it.
- **One burning cell can light the others.** Ten cells stand 1.1 mm apart and nothing between them stops a fire. A US Navy laboratory heated one cell until it burned, in two packs with 2 mm of air between the cells: both times the fire took every cell ([report](https://www.cpsc.gov/s3fs-public/CPSC-NSWC_Hoverboard_TestingReport10282019-6bCleared-Clean%20%281%29.pdf), pages 61 to 65 of the file).
- **It fits one height.** The knee's axis stands 523 mm above the floor, and that must match the sound side. Spacers make it up to 20 mm more; a shorter shin has to be drawn. The foot has its own sole; whether it goes into a shoe has not been checked.
- **It cannot be ordered as it stands.** 483 kinds are bought, and for 310 of them no maker is chosen; the list then names the one property that decides. 952 of the 1,193 kinds have a size that is our own choice, not published and not computed.
- **How loose it gets has not been added up.** Every part may be at its limit at once; what the wearer would then feel at knee and ankle is not known.
- **How loud it is** is not known, nor whether a telephone disturbs its sensors, nor how it wears.

`python making/check_files.py --numbers` prints every number on this page that comes from a file, and the file.

## See it

    . ~/shop/env.sh; node page/build.mjs --at HEAD

Then open `page/site/index.html` in a browser; it loads nothing from the network. Pull at any piece. One that is held says what holds it. Take the leg apart to the last ball and put it together again, in any order: the page tells you what stands in the way, and where nobody has worked that out it says so. Ten building mistakes can be tried; the others are left out, because nobody has proven what they do.

`page/disco.html` is the same leg as one file of 7 MB that runs inside a post: no worker, no WebAssembly, no network. The leg walks alone until you touch a part, by one stride computed for two sound legs. The man, the pictures and the mistakes are not in it, and its solids are coarser. `node page/build/post.mjs` makes it from the built page.

A new shape makes the first build slow, up to hours, because the page must work out what stands in whose way. With `--have` it leaves that open and says so.

## Make it again

Linux, up to 11 GB of tools, all kept in `~/shop`; delete that folder to undo it.

    ./setup.sh                 # gets the tools, once
    ./rebuild.sh FOLDER        # draws the leg again from its sources in an empty folder and says what differs
    ./check.sh                 # twelve checks, two minutes; three fail today, on faults that NEXT.md names: rooms, ways, threads

Run once from a clean clone in an empty folder, with `--past`, on commit 7ad1a46: 15 minutes, 22 of 25 steps. Ten of the twelve sections came out of their scripts exactly as they lie here; the page was built from them and passed its tests. **It does not come out whole.** The cables differ, because a second script (`v2/loom_shift.py`) moved them after they were drawn, and four battery parts have the same size and volume but another mesh, up to 0.2 mm apart. Without `--past` it stops at the cables. What it takes from store instead of making it again, such as the pictures, the walk and the proof of the order, it names at its end.

## Change it for somebody

There is no program that draws this leg for another body. By hand:

1. `v2/layout.py` holds what all sections share: outline, axes, where each drive sits and how far it travels.
2. One section, one script: `python v2/knee.py` draws the knee again. The rules for whoever does that are in `v2/BUILDERS.md`.
3. `python v2/check.py knee` says what it now cuts into, `python order/prove.py knee` whether it still goes together, `python analysis/leg2/mass.py` what it now weighs.

## Where things are

| Folder or file | What is in it |
|---|---|
| `v2/` | the drawing: one script for each of the twelve sections, their lists (`out/`), their packed solids (`mesh/`), the boards' circuits (`circuits/`) |
| `order/` | one record for each section: what every kind of piece does, what goes wrong without it, how it is made, where its size comes from, and the step in which it arrives. `main.json` is the one order of the whole leg, `prove.py` the program that runs it |
| `parts.csv` | every kind of piece with count, material, bought or made, maker, size and weight; written by `making/parts.py` |
| `analysis/leg2/` | weight, motors, battery, strength, switched off; the heat sums are there too, not solved |
| `analysis/air/` | the cooling air inside the cover: two programs and a test slot; not solved |
| `analysis/gait/`, `validation/gait/` | how people walk, climb and trip, from published measurements, and how far our curves miss people they never saw |
| `validation/structure/` | the two strength programs against published tests |
| `walker/` | the man who walks and is shoved, and the tests he has to pass |
| `page/` | the page |
| `person/`, `renders/` | the man in the pictures; the pictures and how they are made |
| `making/` | makers (`makers.json`); five materials told down to the atom: steel, magnet, copper, laminate, cell; limits; the checks |
| `research/` | strength loads, what wearers say, published legs to compare with. `research/edge` asks whose fault a fall is; its runs were made with an earlier walker on an earlier leg |
| `frontier.jsonl` | things people learned about artificial legs, mostly by failing, since the 18th century, with their own words and the source |
| `faults.md` | what we got wrong, and what became of it |
| `decisions.jsonl`, `making/moments.md` | what was chosen and why, from the first evening on; much of it is about an earlier leg and a second limb that were given up |

## Whose work this stands on

Walking: Lencioni and others 2019. Stairs: Molinaro and others 2024. Stumbles: King and others 2019. Motors, drives and legs to compare with: the Open Source Leg project, the University of Michigan, mjbots (moteus), the catalogues of TQ and SKF. Every source is linked where it is used. Read its own terms before you use its data.

## Licences

- code: MIT
- hardware (the drawing in `v2/`, the records in `order/`, `parts.csv`): CERN-OHL-P-2.0
- text, pictures and computed data: CC BY 4.0

Not ours:

- **the man:** body, skin, eyes and shirt from MakeHuman, CC0; his boot by inciprocal.com and his cap by vanart, both CC BY 4.0, changed (`person/LICENCES.md`). What he is made from, about 700 MB, is fetched by `person/fetch.sh`
- **the two bought motor drives:** the moteus n1 by mjbots, Apache License 2.0; where its parts sit was taken from its public files (`v2/n1/ORIGIN.txt`)
- **walking and stair data:** CC0 and CC BY 4.0, one by one in `analysis/gait/README.md`
- **the letters engraved on the parts:** DejaVu Sans and Ubuntu, free typefaces under their own licences
- **three.js:** MIT
- **the short quotations** in `frontier.jsonl` belong to their authors and stand with their sources
