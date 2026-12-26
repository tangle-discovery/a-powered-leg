# Whose fall was it?

When an above-knee user is tripped or shoved and falls, is it the leg's fault or the body's, and what would the leg need to know a tenth of a second sooner?

**So far: we cannot say.** No walker has passed the gate we set before running anything (able body survives at least 36 of 40 trips), so the 48 falls meant for blame were not run. The best and last one, 8f061c8, survives 29.

| Falls in 40 trips, as on the published rig | f655af9 | 878e825 | 8f061c8 | People |
|---|---|---|---|---|
| Able, 1.1 m/s | 40 | 28 | **11** (16 to 43%) | 1 of 190 |
| Same body, moves found by search | 22 | 1 | **1** (0 to 13%) | |
| Passive leg, 0.8 m/s | 36 | 32 of 36 | **27 of 36** (59 to 86%) | 28 of 50 |
| Powered leg, 0.8 m/s | 40 | 12 | **5** (6 to 26%) | too few to compare |

Nine of the eleven able falls come from trips in the middle of swing (9 of 14; early 1 of 9, late 1 of 17). The walker agent's own count, 35 of 42, used one body of 80 kg; these are 40 people of 60 to 100 kg.

**The half that is a result.** Same able body, same strength limits, reflex delay and muscle lag, but a search that knows the whole fall in advance: 39 of 40 trips can be survived. So ten of the eleven falls were not in the muscles. They were in what the reflexes did. Drawing: `same-trip.svg`; words for a visitor: `exhibit.json`.

**What it does not show.** The search is clairvoyant; nobody could do it. And it is not independent of the reflexes, as we had believed: with the older gains (f655af9) the same search saved only 18 of 40, because after 1.25 s the reflexes must carry on. Found means possible. Not found means nothing.

**Predicted and got** (PREDICTION.md, aefbbed, for walker 878e825): able survival 40%, got 30%. With the search 80%, got 97.5%: wrong. Passive falls 80%, got 89%. Everything about blame and lead: not tested. The 4-fall pilot (seed 501) is in `runs/` and proves nothing.

**What a model needs before it may blame a leg.** To fall as rarely as people in the same trips, in every part of swing; an able twin that survives each fall charged to the leg; reflexes tuned on trips, not only on walking.

**How it could mislead.** One plane: no side-step, no leg swung wide. Hip strength and muscle lag are assumed. One reflex recipe for everybody. A block that never moves. No harness, belt or fear. Able and prosthetic walkers go at different speeds, as published; at 0.8 m/s the able one (8f061c8) falls 5 of 40, the same as the powered leg.

**The experiment for somebody with a lab.** The Vanderbilt trip rig (Eveld 2022, King 2024) aims its block at the foot, so it already knows the trip is coming. Wire that signal to a powered knee: 0 or 100 ms before contact, crossed with a trunk sensor on or off, wearer blind to which. Count harness-caught falls. To see 54% become 34% takes about 95 trips per condition, more because trips by one person resemble each other.

Repeat all of it on another walker: `./all.sh <commit>`. The rules for walkers after d527bd5 were fixed before their results: AMENDMENT-1.md. The second question, how to fall: README-2.md. Earlier answers: PRIOR.md.

## Changes since the prediction
1. The search for already-survived disturbances stops after 40 draws per kind. Touches the harm check only.
2. Harness fault: cases were rebuilt with the walker's `reset()`, which kept a flag from the trip. All runs before the fix were invalid, deleted and repeated.
3. Added after reading the gate: able walker at 0.8 m/s. Exploratory.
4. AMENDMENT-1.md, for walkers after d527bd5.
5. `same-trip.svg` and `exhibit.json` redrawn with walker 8f061c8, which has the same rule for choosing the trip: the able fall nearest mid-swing that the search saves.
6. People's falls: we had 0 of 190 from King 2024. King 2019, the paper it cites, names one fall into the harness; Eveld 2022 says 0 of 214. The table now gives the least kind figure.
7. The gate again on eff4d59, the walker on the page at 03:40 UTC, whose falling body now only brakes: every one of the 116 trips ends as on 8f061c8. Able 29 of 40, 39 with the search.
