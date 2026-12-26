# The person

An invented man of 1.80 m in work shorts, T-shirt, cap and one boot, whose LEFT thigh ends in the socket of `v2/`. He is nobody: no photograph of a person was used as a model. Nothing here has been built or worn. Whose work he is made from: `LICENCES.md` (two scans must be credited wherever he is shown).

## For whoever puts the leg on him (Blender 4.2)

    import sys; sys.path.insert(0, "<repo>/person"); import person, motion
    P = person.add()                      # puts the collection PERSON into the scene (metres, z up, x forward, y left)

    w = motion.walk(P)                    # one computed stride, a pose for every sixtieth of a second; motion.stumble(P) for the trip
    F = P.film(w)                         # cloth over the whole movement (long: do it on the farm with film.py), then kept in $PERSON_OUT/film
    M = P.at(F, i)                        # shows picture i; w[i]["travel"] is how far he has walked (metres; he stays near x=0)

    M = P.pose(person.WALK["mid_stance"]) # or one pose, from any dictionary of joint angles in degrees; dressed, but without the folds of the pose
    P.drape()                             # cloth for that one pose, come to rest (about 10 minutes with 8 processors, then kept)

- **Same coordinates as the leg.** In the neutral pose the leg's own coordinates (v2/layout.py, divided by 1000) are the world, the floor at `FLOOR_Z`, which is read from there and not copied. He wears the leg on his left. Inside this folder the sums are done for the mirror picture with the floor at 0: **in the names of all angles and bones `R` is the side of the machine, `L` his sound leg.**
- `M` holds three 4x4 matrices, `M["thigh"]`, `M["shank"]`, `M["foot"]` (metres). Multiply the places of the pieces of each group of `layout.GROUPS` with the matrix of its group. The drives (`kbody krod abody arod`) follow from the knee and ankle angle in `M["angles"]`.
- He ends inside the socket: his thigh ends below the brim, in the liner's inner shape. The socket, the liner and everything below are yours. The person brings only skin, cloth, boot and cap.
- The cloth falls over the socket's real outside (`src/brim.npz`). After a change of the socket: `python person/brim.py left`. After a change of the machine's sole: `python person/feet.py sole`.
- `P.look.sharp(metres)` before each picture: how much of him one point of the picture covers. Threads finer than that are left out, or they turn into false grain.
- `$PERSON_OUT` (default `~/person_out`) holds cloth and sewing pictures; `$PERSON_PYTHON` is the Python with numba and scipy for `fall.py`. Do the cloth on the farm.

## Arms, hands, knee, pocket

- Arms hang 7 to 8 degrees out (`shoulder_out`), or they would hang inside the hips. Before cloth is solved `cloth.arms_clear` looks for an arm nearer than 12 mm to the trunk and **refuses to solve**; the program still ends without an error, so read what it says.
- `watch.py` runs the solver and ends it when the cloth stands more than 40 cm off what it lies on (worn cloth: up to 9 cm) or moves faster than 40 m/s. Then nothing is kept and nothing is drawn.
- In a fall `motion.landing` chooses wrist and palm for each picture so that the hands lie on the floor and not in it. These angles are assumed, and the caption says so.
- Four things are changed after the solve, only as drawn: shallow dents and a net of fine creases lie on the shorts (`cloth.creased`, `trim.Sheet.crumple`), the last 3.5 to 5 cm of both hems are smoothed (`cloth.hemmed`, `cloth.flat_hem`; the solver folds a hem like paper), the finger ends are broader (`person.blunted`), and the boot's toes are let down until the tread touches (`person.settled`).
- The kneecap is a height map on the skin (it needs subdivision 2 in the picture). The large folds come from the solver.
- What lies under his skin is drawn by hand, not scanned: tendons, veins, knuckles and folds of the hands, shin, calf, veins and kneecap's surroundings of the sound leg (`relief.py`; `python3 person/relief.py OUTDIR` shows the maps). Both hands follow one plan, mirrored, each with its own small irregularities. The hands are 6.5 % narrower and 5 % thinner than the base shape's (`person.blunted`): chosen by eye beside photographs.

## The angles (degrees, all zero = standing straight, arms hanging)

`hip_R hip_L` thigh forward +. `hip_out_R hip_out_L` thigh outward +. `knee_R knee_L` bend +. `ankle_R ankle_L` toes up +. `toes_L` toes up +.
`trunk` lean forward +. `trunk_side`, `trunk_turn` to his left +. `pelvis_turn pelvis_side pelvis_tilt head head_turn head_side`.
`shoulder_R shoulder_L` arm forward +. `shoulder_out_R shoulder_out_L`. `elbow_R elbow_L` bend +. `palm_* wrist_*`. `grip_R grip_L` 0 open to 1 fist.
`root=(x,y,z)` moves the hips (metres). `stand="L"` or `"R"` puts that foot on the floor; `"both"` puts the artificial foot down and bends the sound knee as little as needed. Without either the pelvis stays where it stands.

## What is measured, computed, assumed

- Hip, knee and ankle: `analysis/gait/gait.json`, a published mean of other bodies. On this body its sound sole hung up to 53 mm off the floor, so `motion.plant` changes it as little as sets both feet down. In the walk the sound hip leaves the table by up to 7.1 degrees, the sound knee by 6.4, the sound ankle by 3.4 and the hip on the machine's side by 3.4. In the stumble these are 9.3, 4.1, 5.2 and 2.1. The machine's knee is untouched; its ankle is held at its 20 degree stop where the published stumble goes 17 further. A film's caption is in its `source.txt`.
- `blender -b -P person/feet.py -- still@0.02 walk stumble` measures the drawn soles against the floor in every picture and fails beyond 1 mm. It passes: in all 287 pictures the lower foot is between 0.8 mm in and 0.4 mm over the floor. Again after `feet.py sole` whenever the shape of the machine's sole changes.
- `python person/clear.py` measures how near the sound leg comes to the machine: in the walk 11 mm at the thighs and 41 mm between the feet, in the stumble the same.
- A motion computed elsewhere: a JSON file as `motion.load` describes it, used like `walk`. There `L` is the machine's side.
- The sound leg has the same curve half a stride later: assumed. Trunk, pelvis turn, arms, fingers: assumed. In the stumble the sound leg, trunk and arms are assumed around the events in the table.
- Forward travel is computed from the foot that carries, without being told the speed: `motion.py` prints it beside the published one.
- Cloth: `fall.py`, 80 000 points for the shorts, 44 000 for the shirt. Its stiffness was chosen by eye, not measured on cotton.

## For the page (three.js)

`person.glb`: skinned, metres, y up, faces +x; bones as below. `person.mjs` sets them from the same angles: `const p = rigPerson(gltf.scene); const M = p.pose({...WALK.mid_stance})`, and returns the same three matrices; `toMatrix4(M.thigh, new THREE.Matrix4())` makes one usable for the leg's z-up metres in the y-up page. three.js drops the dots from bone names; `person.mjs` knows.
The clothes follow the bones only; they do not fall, so their folds stay the same in every pose. Skin and cloth were looked at in the five poses of `WALK` only. `node person/proof.mjs <node_modules> <out>` draws him in three.js.

`pelvis spine chest neck head`, and for each side `.L .R`: `clavicle upperarm forearm forearm_twist hand thigh shin foot toes thumb1..3 index1..3 middle1..3 ring1..3 little1..3`.

## To remake him

    sh person/fetch.sh && python person/body.py && python person/assets.py      # src/, only if the sources change
    blender -b -P person/light.py                                               # person.glb and the tables in person.mjs
    blender -b -P person/shot.py -- out.png walk@0.55 full 1100 128              # a picture; walk@0.55 is that moment of the stride, still@0.02 one moment with the cloth at rest
    blender -b -P person/film.py -- walk stumble                                # cloth for the films, without pictures
    person/film.sh walker/motion/NAME.json ...                                  # from computed motions to finished films, on the farm: cloth, pictures, the title of title.py, NAME.mp4
