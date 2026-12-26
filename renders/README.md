# The pictures

All of them are renderings of our own solids. **Nothing here has been built, worn or tested.** The person is invented; he, his clothes and the workshop are not part of the machine.

| picture | what it shows |
|---|---|
| `hero.jpg` | he walks at 1.25 m/s after the published gait of healthy people, not by our walker; the leg's heel has just come down, its knee bent 8 degrees |
| `leg.jpg` | the leg alone, held round the socket's neck by a bench holder; holder and workshop are not part of the machine |
| `open.jpg` | cut along its middle: the near half is really cut away and the cut faces are closed; shafts, screws, balls, springs and cells are left whole |
| `apart.jpg` | the sections hung apart. The loom lies flat, every wire as long as in the leg; the order of its branches is chosen for the picture (`loomtree.py`). This is not the order of assembly: that is in `order/` |
| `walk.mp4` | 15 seconds at true speed, no sound: the walk that a computed man learned on this leg (`walker/motion/powered-walk.json`). It has passed no test. The man is drawn from commit 4e7d656 of `person/`. There his shorts stood through the shirt as small light specks; they were painted over in the finished pictures (`person/specks.py`), on the shirt only. The cause is mended since (3a012ea), but the machine that draws was gone before the film could be drawn again |

    python v2/meshes.py unpack            # the solids as meshes
    renders/make.sh draft                 # all four, small, on this computer; or: renders/make.sh final hero
    COMMIT=abc1234 renders/make.sh final  # all four, 3840 wide, of that very commit, on graphics cards
    python v2/shoot.py checkpose          # measures that both drives stay on their pins in 117 poses; every picture starts with this

The leg is bent by the joints in `v2/layout.py`, the person by `person/`; the two agree or the picture is not made (the number is in the log). He is never rendered without clothes.

`make.sh` draws a clean copy of the commit, never the folder as it lies. `renders/NAME.jpg` is 1600 wide for the page, `renders/full/NAME.jpg` is as drawn. Both say inside the file which commit they show and that it is drawn, not built (`file renders/hero.jpg` prints it); `pictures.json` holds the same number, `making/one_commit.py` reads it. The hero needs the cloth of the walk, solved by `person/` (`PERSON_DIR`).

`renders/farm.sh RUN SHOTS WIDTH SAMPLES` draws any shot on a machine with graphics cards. Films, 60 pictures a second:

    MOTION=walker/motion/powered-walk.json FRAMES=776:1512:1 GPUS=4 JPG=1 FILMOUT=inside renders/farm.sh RUN inside 1080 64
    FILM=walk PERSON_DIR=... FRAMES=69:137:1 GPUS=4 JPG=1 FILMOUT=walk renders/farm.sh RUN walkfilm 1600 96

`inside` is the leg cut open while it takes a step, eight times slowed: the shin stands still, thigh and foot swing by the angles of the motion file, and each screw turns by the travel this asks of its drive (one turn for its lead). The balls step along their circuit. Not slowed, the knee's screw would turn up to 1.2 times between two pictures of the walk and 1.7 times when he trips (`python v2/shoot.py turns walker/motion/powered-*.json`). `walkfilm` and `fallfilm` show him walking and stumbling.

The man's boot: inciprocal.com, cap: vanart, both CC BY 4.0, changed. His other sources: `person/LICENCES.md`.

What is painted on and not in the solids: the weave of the carbon, tool marks and parting lines (each part's own, read from its record in `order/` by `marks.py`), rubbed edges, grease, wood dust in corners and on what looks up, fingerprints, hairlines on the round caps, loose fibres and the doubled, puckered hems of the sleeve, the crossed pattern of cables' braid.

`materials.py` holds every finish once and writes `materials.json` and `tex/`; `materials.mjs` turns them into three.js materials for the page.
