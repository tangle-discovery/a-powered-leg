# Materials and light in v2/shoot.py

Colours, roughness and coats live in one place: `renders/materials.py`, which writes `renders/materials.json` and the tiles in `renders/tex/`. The pictures read `linear`, `rough`, `metal`, `coat`; the page spreads `three` into a MeshPhysicalMaterial. Nothing outside is used: no photograph, no bought texture. Colours were chosen by eye beside photographs of real legs, not measured.

To change a finish: edit `renders/materials.py`, run it, commit it with the json. To give one part two finishes: the mesh file holds `"<id>:m"` (one number per triangle) and the part's entry `"mats": ["al_black", "al_milled"]`.

The pictures add what a page cannot afford:
- **Marks of making**: `renders/marks.py` reads every part's own steps (`made` in `order/*.json`) and gives eight numbers: turned, milled, ground, rolled, bead-blasted, moulded, oiled, on the ground. Turning leaves a groove every 0.12 mm round the axis (the script finds the axis on the mesh), milling arcs 0.35 apart, grinding fine uneven scratches; tumbling, blasting and polishing wear them down. Moulded parts get a parting line 0.12 wide, oiled ones an uneven film, soles dust. Pitch and depth of the marks are assumed values. To change what a part shows, correct its record. `python renders/marks.py frame_left` prints one part.
- **Anodised**: the oxide follows the lines beneath it; corners rubbed to bare metal in places, at about a third of the strength that looks "worn".
- **Carbon**: 2x2 twill, 2.0 mm per tow (makers of 200 g cloth from 3K yarn give 5.0 threads per cm both ways: R&G style 452-5, Composites Plaza, Easy Composites 210 g; read in search results, their pages could not be opened from here), under a clear coat with slight orange peel. The pattern comes from the direction of the fibres: warp and weft mirror a lamp two ways. The cloth is wrapped round the leg's own axis, so carbon parts are exported in leg coordinates (T = identity). `carbon_edge` shows plies 0.28 mm apart.
- **Cut faces**: the mesh is really clipped at y=0 and capped; the cap is satin metal of the part's own kind with fine saw lines, on every part in another direction. Parts named screw, bolt, pin, shaft, ball, spring coil, cell, dowel or rivet stay whole when their middle is on the cut.
- **Metal is darker than it seems**: aluminium 0.46 linear, steel 0.33, titanium 0.29. Brighter values photograph like white paint.

**Light**, the same for all pictures: cast concrete wall 3 m behind with daylight on it, ground floor, one soft light 1.2 x 1.8 m from the left, two thin strips behind for the long edge lines; `front` adds a large weak one beside the camera, which reaches into the windows. No lamp stands inside the leg. A black leg needs a pale wall: in front of a dark one it disappears; and it needs a weak key, because a strong one turns black into grey.

`python v2/shoot.py checkpose` measures on the meshes that the drives stay on their pins while knee and ankle bend.
