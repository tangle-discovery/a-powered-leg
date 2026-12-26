# The hand-over between the heat sum and the air sum

**State on 25 December: not solved.** Nothing below gives a temperature, a weight or a time that may be quoted. The card's flows are withdrawn: with 2 cells across slots of 1.5 mm it loses 40 to 48 speed heads instead of about 2 (`analysis/air/slot.py`, `analysis/air/check.json`, narrow_slot). OpenFOAM ran away on 0.75 mm cells in four of five settings; the fifth was held for 50 rounds and had not settled. The chain described here was never run to its end on the leg as drawn.

`analysis/leg2/heat.py` works out where heat is made and how it runs through metal. `analysis/air/` solves the air. They meet at the walls, and use the wall names of `analysis/air/geom.py`.

**The heat sum gives** (`analysis/leg2/heat_walls.json`, written by `heat.py`; rerun when the solids change): for each case, the watts that must leave each wall and the wall temperature we expect (degrees C, room 30 C). Until the file has `"ready": true` its numbers are a first guess; only the names and the form are fixed.

**The air sum gives back** `analysis/air/result.json`:

```
{"made_from": "",                       # leg.fingerprint() of analysis/leg2/leg.py, so that an old answer is noticed
 "check": {"experiment": "", "link": "", "miss_pct": 0},        # the published experiment solved first
 "cases": {"<name>": {
     "room_C": 30, "wind_m_s": 0, "still": true, "trousers": false,       # one still, one walking at least; trousers if you can
     "meshes": [{"cells": 0, "W_total": 0}, {"cells": 0, "W_total": 0}],   # two meshes at least
     "inside_air_C": 0,                 # volume mean of the air behind the covers
     "vent_W": 0,                       # heat carried out through gills and gaps
     "walls": {"ankle_motor": {"area_cm2": 0, "T_C": 0, "W_air": 0, "W_ray": 0}}}}}   # W leaving that wall into air, and by radiation (0 if not solved; say so)
```

- Drive the walls by **temperature** (fixed, from `heat_walls.json`), not by watts. Then each answer is a conductance and stays usable when the watts change.
- For a cover, give both faces: `shin_lower` (outside) and `shin_lower_inside`. The same for `frame` and `frame_inside`: its outer face is on the outline and sees the room.
- A second still case with every wall 15 K cooler tells how much the coefficients move with temperature. Worth more than a third mesh.

**What the heat sum does with it.** Per wall: `h = W_air / (area x (T - T_ref))`, with `T_ref` = `inside_air_C` for walls behind the covers and `room_C` for walls outside; `vent_W / (inside_air_C - room_C)` is the way out through the gills. `heat.py` replaces its own films (computed for free convection on plain plates and cylinders) by these, keeps the metal paths, and prints both answers side by side.

## Touch comes first

**At their touch limits the frame can shed 10 W and all shells together 26 W; the leg makes 54 to 102 W at 80 kg (30 C room, level, 1.25 m/s, shorts).**

The drive boards come before that: each cuts its current by the maker's rule from 68 C (margin 7 K, his own is 25) and stops all torque at 75 C on its own thermistor. Minutes of level walking at 30 C, long trousers, until it starts to cut / until this walk gets too little / until it stops, stages on the frame as drawn, then on their own plate in the air (0.4 W/K, assumed):

| walker | on the frame | own plate |
|---|---|---|
| 60 kg, 1.51 Nm/kg | 24 / 24 / 28 | never / never / never |
| 60 kg, 1.2 Nm/kg | 28 / 32 / 34 | never / never / never |
| 80 kg, 1.51 Nm/kg | 10 / 10 / 12 | 32 / 32 / 38 |
| 80 kg, 1.2 Nm/kg | 16 / 18 / 20 | 90 / 96 / 126 |
| 100 kg, 1.51 Nm/kg | 4 / 4 / 6 | 16 / 16 / 20 |
| 100 kg, 1.2 Nm/kg | 10 / 10 / 10 | 30 / 30 / 34 |

Written by `python heat.py`; computed, nothing is built. A rating holds only if the windings stay below 120 C **and** no reachable face is too hot. A hand for up to a minute: bare metal 51 C, plastic 60 C ([ISO 13732-1 as quoted by the US Consumer Product Safety Commission](https://www.cpsc.gov/s3fs-public/Federal-Register-Notice-Amendment-to-Standard-for-All-Terrain-Vehicles-Notice-of-Proposed-Rulemaking.pdf)). That table names neither carbon nor rubber. By our own skin model (touch.py, on the careful side of NASA's published rule by 1 to 12 K) 1 mm of rubber on a warm frame is as safe as bare metal at 51 C up to 60.4 C, and carbon with a warm metal sheet behind it up to 53.8 C: so 53 C for the shells here. "Longer touch": a minute or more, 44 C on every face (a hand that rests, a seated leg against the other calf). No rubber is counted: strips on the edges leave the flat faces bare.
Kilograms at 1.51 / 1.2 Nm/kg of push-off (able-bodied / wearers of the Open Source Leg), motors in star where not said, level, 1.25 m/s, film on the outside on the unlucky side (frame 7.8 W/m2K), rays apart (emissivity: frame 0.8, carbon 0.85).

Shorts, wind reaches the leg:

| change | limit | hour, 20 C | hour, 30 C | working day, 20 C | working day, 30 C |
|---|---|---|---|---|---|
| drawn: resin and greased discs | copper | 73 / 89 | 71 / 86 | 89 / 111 | 82 / 104 |
| drawn: resin and greased discs | board | 55 / 63 | 42 / 46 | 70 / 86 | 59 / 70 |
| drawn: resin and greased discs | a minute's touch | 42 / 48 | <40 / <40 | 67 / 79 | 45 / 53 |
| drawn: resin and greased discs | **all, a minute** | 42 / 48 | <40 / <40 | 67 / 79 | 45 / 53 |
| drawn: resin and greased discs | all, 44 C | <40 / <40 | <40 / <40 | 54 / 62 | <40 / <40 |
| drawn: resin and greased discs, motors in delta | copper | 72 / 88 | 70 / 85 | 87 / 110 | 81 / 103 |
| drawn: resin and greased discs, motors in delta | board | 45 / 51 | <40 / <40 | 58 / 69 | 47 / 53 |
| drawn: resin and greased discs, motors in delta | a minute's touch | 40 / 45 | <40 / <40 | 64 / 77 | 43 / 49 |
| drawn: resin and greased discs, motors in delta | **all, a minute** | 40 / 45 | <40 / <40 | 58 / 69 | 42 / 49 |
| drawn: resin and greased discs, motors in delta | all, 44 C | <40 / <40 | <40 / <40 | 51 / 60 | <40 / <40 |
| drawn: resin and greased discs, stage losses 1.45 times higher | copper | 72 / 89 | 70 / 86 | 88 / 110 | 81 / 104 |
| drawn: resin and greased discs, stage losses 1.45 times higher | board | 44 / 49 | <40 / <40 | 61 / 71 | 46 / 51 |
| drawn: resin and greased discs, stage losses 1.45 times higher | a minute's touch | 40 / 43 | <40 / <40 | 65 / 77 | 42 / 48 |
| drawn: resin and greased discs, stage losses 1.45 times higher | **all, a minute** | 40 / 43 | <40 / <40 | 60 / 71 | 42 / 48 |
| drawn: resin and greased discs, stage losses 1.45 times higher | all, 44 C | <40 / <40 | <40 / <40 | 51 / 59 | <40 / <40 |
| drawn, stages on their own plate in the air | copper | 74 / 91 | 72 / 87 | 94 / 115 | 85 / 108 |
| drawn, stages on their own plate in the air | board | 73 / 89 | 71 / 86 | 94 / 113 | 85 / 105 |
| drawn, stages on their own plate in the air | a minute's touch | 48 / 56 | <40 / <40 | 73 / 88 | 57 / 67 |
| drawn, stages on their own plate in the air | **all, a minute** | 48 / 56 | <40 / <40 | 73 / 88 | 57 / 67 |
| drawn, stages on their own plate in the air | all, 44 C | <40 / <40 | <40 / <40 | 63 / 75 | <40 / <40 |
| drawn, guard 3.5 mm off, open windows | copper | 71 / 87 | 68 / 84 | 84 / 107 | 79 / 100 |
| drawn, guard 3.5 mm off, open windows | board | 50 / 57 | <40 / <40 | 66 / 79 | 55 / 62 |
| drawn, guard 3.5 mm off, open windows | a minute's touch | 71 / 86 | 64 / 77 | 83 / 106 | 76 / 100 |
| drawn, guard 3.5 mm off, open windows | **all, a minute** | 50 / 57 | <40 / <40 | 66 / 79 | 55 / 62 |
| drawn, guard 3.5 mm off, open windows | all, 44 C | 49 / 57 | <40 / <40 | 66 / 79 | 55 / 60 |
| drawn, guard 3.5 mm off, panes | copper | 71 / 87 | 68 / 83 | 83 / 106 | 79 / 100 |
| drawn, guard 3.5 mm off, panes | board | 49 / 56 | <40 / <40 | 66 / 78 | 55 / 61 |
| drawn, guard 3.5 mm off, panes | a minute's touch | 71 / 86 | 63 / 76 | 83 / 106 | 75 / 100 |
| drawn, guard 3.5 mm off, panes | **all, a minute** | 49 / 56 | <40 / <40 | 66 / 78 | 55 / 61 |
| drawn, guard 3.5 mm off, panes | all, 44 C | 49 / 56 | <40 / <40 | 66 / 78 | 55 / 59 |
| guard with panes, stages on their own plate | copper | 72 / 88 | 70 / 85 | 89 / 111 | 82 / 104 |
| guard with panes, stages on their own plate | board | 72 / 88 | 70 / 85 | 89 / 109 | 79 / 103 |
| guard with panes, stages on their own plate | a minute's touch | 71 / 86 | 66 / 79 | 89 / 109 | 79 / 103 |
| guard with panes, stages on their own plate | **all, a minute** | 71 / 86 | 66 / 79 | 89 / 109 | 79 / 103 |
| guard with panes, stages on their own plate | all, 44 C | 59 / 71 | <40 / <40 | 83 / 101 | 63 / 75 |
| + sheet, ankle can to calf shell, 0.5 W/K | copper | 77 / 95 | 74 / 91 | 100 / 119 | 90 / 112 |
| + sheet, ankle can to calf shell, 0.5 W/K | board | 58 / 69 | 47 / 53 | 73 / 89 | 63 / 74 |
| + sheet, ankle can to calf shell, 0.5 W/K | a minute's touch | 49 / 58 | <40 / <40 | 73 / 87 | 54 / 63 |
| + sheet, ankle can to calf shell, 0.5 W/K | **all, a minute** | 49 / 58 | <40 / <40 | 72 / 87 | 54 / 63 |
| + sheet, ankle can to calf shell, 0.5 W/K | all, 44 C | <40 / <40 | <40 / <40 | 60 / 72 | <40 / <40 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | copper | 80 / 100 | 77 / 95 | 107 / 120 | 94 / 115 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | board | 63 / 75 | 54 / 61 | 75 / 93 | 66 / 80 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | a minute's touch | 59 / 70 | 40 / 45 | 78 / 95 | 61 / 73 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | **all, a minute** | 59 / 70 | 40 / 45 | 75 / 92 | 61 / 73 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | all, 44 C | 47 / 55 | <40 / <40 | 69 / 82 | <40 / 41 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | copper | 79 / 99 | 76 / 94 | 108 / 120 | 95 / 116 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | board | 76 / 99 | 72 / 89 | 108 / 120 | 90 / 110 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | a minute's touch | 72 / 88 | 60 / 73 | 94 / 113 | 76 / 95 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | **all, a minute** | 72 / 88 | 60 / 73 | 94 / 113 | 76 / 95 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | all, 44 C | 62 / 75 | 41 / 46 | 78 / 97 | 60 / 73 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | copper | 82 / 106 | 79 / 99 | 106 / 120 | 94 / 116 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | board | 80 / 104 | 74 / 98 | 106 / 120 | 91 / 111 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | a minute's touch | 73 / 88 | 61 / 73 | 92 / 110 | 75 / 91 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | **all, a minute** | 73 / 88 | 61 / 73 | 92 / 110 | 75 / 91 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | all, 44 C | 63 / 75 | 40 / 44 | 77 / 94 | 56 / 66 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | copper | 81 / 103 | 78 / 96 | 113 / 120 | 97 / 118 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | board | 69 / 82 | 58 / 68 | 80 / 101 | 72 / 87 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | a minute's touch | 61 / 73 | 42 / 48 | 83 / 102 | 67 / 80 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | **all, a minute** | 61 / 73 | 42 / 48 | 79 / 101 | 67 / 80 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | all, 44 C | 50 / 58 | <40 / <40 | 73 / 88 | 45 / 53 |

Long trousers, no wind:

| change | limit | hour, 20 C | hour, 30 C | working day, 20 C | working day, 30 C |
|---|---|---|---|---|---|
| drawn: resin and greased discs | copper | 70 / 85 | 66 / 81 | 82 / 104 | 77 / 97 |
| drawn: resin and greased discs | board | 45 / 52 | <40 / <40 | 63 / 74 | 50 / 57 |
| drawn: resin and greased discs | a minute's touch | <40 / <40 | <40 / <40 | 55 / 65 | <40 / <40 |
| drawn: resin and greased discs | **all, a minute** | <40 / <40 | <40 / <40 | 55 / 65 | <40 / <40 |
| drawn: resin and greased discs | all, 44 C | <40 / <40 | <40 / <40 | <40 / 41 | <40 / <40 |
| drawn: resin and greased discs, motors in delta | copper | 69 / 84 | 64 / 79 | 81 / 102 | 76 / 95 |
| drawn: resin and greased discs, motors in delta | board | <40 / 41 | <40 / <40 | 52 / 59 | 40 / 42 |
| drawn: resin and greased discs, motors in delta | a minute's touch | <40 / <40 | <40 / <40 | 53 / 62 | <40 / <40 |
| drawn: resin and greased discs, motors in delta | **all, a minute** | <40 / <40 | <40 / <40 | 51 / 59 | <40 / <40 |
| drawn: resin and greased discs, motors in delta | all, 44 C | <40 / <40 | <40 / <40 | <40 / <40 | <40 / <40 |
| drawn: resin and greased discs, stage losses 1.45 times higher | copper | 69 / 85 | 64 / 79 | 81 / 103 | 77 / 96 |
| drawn: resin and greased discs, stage losses 1.45 times higher | board | <40 / <40 | <40 / <40 | 54 / 59 | <40 / <40 |
| drawn: resin and greased discs, stage losses 1.45 times higher | a minute's touch | <40 / <40 | <40 / <40 | 53 / 62 | <40 / <40 |
| drawn: resin and greased discs, stage losses 1.45 times higher | **all, a minute** | <40 / <40 | <40 / <40 | 53 / 59 | <40 / <40 |
| drawn: resin and greased discs, stage losses 1.45 times higher | all, 44 C | <40 / <40 | <40 / <40 | <40 / <40 | <40 / <40 |
| drawn, stages on their own plate in the air | copper | 71 / 86 | 68 / 83 | 86 / 109 | 81 / 102 |
| drawn, stages on their own plate in the air | board | 71 / 86 | 65 / 81 | 86 / 107 | 77 / 101 |
| drawn, stages on their own plate in the air | a minute's touch | <40 / 40 | <40 / <40 | 65 / 77 | 46 / 54 |
| drawn, stages on their own plate in the air | **all, a minute** | <40 / 40 | <40 / <40 | 65 / 77 | 46 / 54 |
| drawn, stages on their own plate in the air | all, 44 C | <40 / <40 | <40 / <40 | 54 / 63 | <40 / <40 |
| drawn, guard 3.5 mm off, open windows | copper | 70 / 85 | 65 / 80 | 81 / 103 | 77 / 96 |
| drawn, guard 3.5 mm off, open windows | board | 44 / 50 | <40 / <40 | 61 / 72 | 48 / 54 |
| drawn, guard 3.5 mm off, open windows | a minute's touch | 60 / 72 | 47 / 56 | 77 / 99 | 70 / 83 |
| drawn, guard 3.5 mm off, open windows | **all, a minute** | 44 / 50 | <40 / <40 | 61 / 72 | 48 / 54 |
| drawn, guard 3.5 mm off, open windows | all, 44 C | <40 / <40 | <40 / <40 | 58 / 70 | <40 / <40 |
| drawn, guard 3.5 mm off, panes | copper | 69 / 85 | 65 / 79 | 80 / 102 | 76 / 95 |
| drawn, guard 3.5 mm off, panes | board | 44 / 49 | <40 / <40 | 60 / 71 | 47 / 53 |
| drawn, guard 3.5 mm off, panes | a minute's touch | 59 / 71 | 45 / 53 | 76 / 96 | 67 / 80 |
| drawn, guard 3.5 mm off, panes | **all, a minute** | 44 / 49 | <40 / <40 | 60 / 71 | 47 / 53 |
| drawn, guard 3.5 mm off, panes | all, 44 C | <40 / <40 | <40 / <40 | 57 / 68 | <40 / <40 |
| guard with panes, stages on their own plate | copper | 70 / 86 | 66 / 81 | 84 / 107 | 79 / 100 |
| guard with panes, stages on their own plate | board | 70 / 86 | 64 / 79 | 84 / 106 | 76 / 100 |
| guard with panes, stages on their own plate | a minute's touch | 61 / 74 | 50 / 58 | 83 / 102 | 73 / 89 |
| guard with panes, stages on their own plate | **all, a minute** | 61 / 74 | 50 / 58 | 83 / 102 | 73 / 89 |
| guard with panes, stages on their own plate | all, 44 C | 40 / 45 | <40 / <40 | 67 / 80 | 40 / 44 |
| + sheet, ankle can to calf shell, 0.5 W/K | copper | 72 / 88 | 70 / 85 | 87 / 109 | 81 / 102 |
| + sheet, ankle can to calf shell, 0.5 W/K | board | 48 / 56 | <40 / <40 | 66 / 78 | 55 / 61 |
| + sheet, ankle can to calf shell, 0.5 W/K | a minute's touch | <40 / <40 | <40 / <40 | 60 / 72 | <40 / <40 |
| + sheet, ankle can to calf shell, 0.5 W/K | **all, a minute** | <40 / <40 | <40 / <40 | 60 / 72 | <40 / <40 |
| + sheet, ankle can to calf shell, 0.5 W/K | all, 44 C | <40 / <40 | <40 / <40 | 44 / 52 | <40 / <40 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | copper | 74 / 91 | 71 / 87 | 91 / 112 | 83 / 105 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | board | 54 / 61 | 40 / 43 | 68 / 82 | 57 / 65 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | a minute's touch | 43 / 50 | <40 / <40 | 66 / 79 | 44 / 51 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | **all, a minute** | 43 / 50 | <40 / <40 | 66 / 79 | 44 / 51 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | all, 44 C | <40 / <40 | <40 / <40 | 53 / 62 | <40 / <40 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | copper | 75 / 92 | 72 / 88 | 95 / 115 | 85 / 109 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | board | 73 / 89 | 70 / 85 | 94 / 112 | 84 / 103 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | a minute's touch | 57 / 70 | 42 / 48 | 76 / 94 | 64 / 78 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | **all, a minute** | 57 / 70 | 42 / 48 | 76 / 94 | 64 / 78 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | all, 44 C | 44 / 52 | <40 / <40 | 66 / 81 | 42 / 48 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | copper | 74 / 92 | 72 / 88 | 90 / 112 | 83 / 106 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | board | 73 / 89 | 70 / 85 | 90 / 109 | 80 / 102 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | a minute's touch | 53 / 62 | <40 / <40 | 74 / 90 | 59 / 71 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | **all, a minute** | 53 / 62 | <40 / <40 | 74 / 90 | 59 / 71 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | all, 44 C | <40 / 41 | <40 / <40 | 61 / 74 | <40 / <40 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | copper | 78 / 97 | 75 / 92 | 105 / 120 | 93 / 114 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | board | 63 / 75 | 54 / 60 | 78 / 96 | 69 / 84 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | a minute's touch | 55 / 64 | <40 / <40 | 78 / 95 | 60 / 72 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | **all, a minute** | 55 / 64 | <40 / <40 | 76 / 95 | 60 / 72 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | all, 44 C | 41 / 45 | <40 / <40 | 68 / 81 | <40 / <40 |

The same hour at 30 C in shorts, a minute's touch, by film on the frame:

| change | 7.8 | 9.7 | 13.6 |
|---|---|---|---|
| drawn: resin and greased discs | <40 / <40 | <40 / <40 | <40 / <40 |
| drawn: resin and greased discs, motors in delta | <40 / <40 | <40 / <40 | <40 / <40 |
| drawn: resin and greased discs, stage losses 1.45 times higher | <40 / <40 | <40 / <40 | <40 / <40 |
| drawn, stages on their own plate in the air | <40 / <40 | <40 / <40 | <40 / <40 |
| drawn, guard 3.5 mm off, open windows | 64 / 77 | 67 / 80 | 69 / 85 |
| drawn, guard 3.5 mm off, panes | 63 / 76 | 66 / 79 | 68 / 85 |
| guard with panes, stages on their own plate | 66 / 79 | 69 / 83 | 70 / 85 |
| + sheet, ankle can to calf shell, 0.5 W/K | <40 / <40 | <40 / <40 | <40 / <40 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | 40 / 45 | 43 / 49 | 46 / 55 |
| guard with panes, stages on their own plate, ankle to calf shell, knee to front shells | 60 / 73 | 63 / 76 | 66 / 80 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | 61 / 73 | 65 / 78 | 69 / 83 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | 42 / 48 | 44 / 51 | 47 / 55 |

The working day: a carpenter's working day of 8.5 hours on this leg: every 10 minutes 2.25 minutes of walking at 1.25 m/s, the rest standing; a flight of stairs every hour; one unbroken walk of 10 minutes in the third hour; half an hour of lunch; about 12,000 at work. Made up by us from published totals: construction workers walked about 15,700 steps a day: https://pmc.ncbi.nlm.nih.gov/articles/PMC10959276/ ; 55 US construction workers had 3 (median 2) bouts of 10 minutes of moderate work a WEEK: https://stacks.cdc.gov/view/cdc/200901 ; people with a below-knee prosthesis: median 4,295 steps a day, the most active twentieth about 10,700: https://pmc.ncbi.nlm.nih.gov/articles/PMC13554556/ . Bout lengths of carpenters on powered legs: nobody has published them that we found.

## Where the watts go

80 kg, room 30 C, end of an hour at 1.25 m/s, drawn leg (resin, greased discs), motors in star, shorts, unlucky film. Brake coil 2.0 W at 2.1 A, may be 1.5 to 4.5: assumed.

| | 1.51 Nm/kg | 1.2 Nm/kg |
|---|---|---|
| made: ankle motor and screw | 59.6 | 22.2 |
| made: knee motor and screw | 22.5 | 20.6 |
| made: knee brake coil | 2.0 | 2.0 |
| made: ankle stage | 4.1 | 2.6 |
| made: knee stage | 2.5 | 2.5 |
| made: main board | 1.5 | 1.5 |
| made: battery | 10.4 | 2.6 |
| made: all | 102.5 | 54.0 |
| into the frame: ankle drive | 48.5 | 17.3 |
| into the frame: knee drive without brake | 11.4 | 14.5 |
| into the frame: knee brake coil | 1.0 | 1.4 |
| into the frame: ankle stage | 1.3 | 1.3 |
| into the frame: knee stage | 0.8 | 1.2 |
| into the frame: inside air with board battery and cans | -5.1 | -3.0 |
| out to the room: frame | 40.3 | 23.4 |
| out to the room: calf shell | 9.9 | 5.3 |
| out to the room: front shells | 12.7 | 6.3 |
| out to the room: cowl | 2.1 | 1.1 |
| out to the room: foot | 3.2 | 2.1 |
| out to the room: stages direct | 0.0 | 0.0 |
| **frame C** | 117 | 83 |
| the frame may shed at 51 C | 9.7 | 9.2 |
| all shells at 53 C | 25.9 | 25.4 |

## What cools the frame's face

Walker of 63 kg, one hour, room 30 C: frame 77 C, calf shell 46 C. Degrees the frame's face loses when one link gains 0.1 or 0.5 W/K (minus: it gets hotter); ankle winding in brackets. Grams: what the metal path weighs for one W/K, way and material assumed.

| link | +0.1 | +0.5 | g for 1 W/K | frame degrees for 10 g |
|---|---|---|---|---|
| frame to room (area, fins, or on through the foot) | 3.9 (4) | 15.2 (16) | 104, aluminium fins 1 mm thick, both faces at 13 W/m2K | 3.8 |
| frame to front and top covers | 2.6 (3) | 8.8 (9) | 29, aluminium 1050 sheet, 229 W/mK, 50 mm of way | 8.8 |
| can to calf shell, ankle (sheet) | 3.0 (9) | 7.7 (22) | 10, graphite sheet, 1000 W/mK and 2.0 g/cm3, 70 mm of way | 30.6 |
| frame to foot | 2.6 (3) | 7.4 (8) | 243, aluminium bar, 160 W/mK, 120 mm of way | 1.1 |
| frame to calf shell | 1.8 (2) | 5.2 (5) | 29, aluminium 1050 sheet, 229 W/mK, 50 mm of way | 6.1 |
| inside air to room (vents) | 1.5 (2) | 5.1 (7) | - | - |
| can to inside air, ankle (fins, moving air) | 1.2 (5) | 3.6 (14) | - | - |
| inside air to covers | 0.9 (1) | 2.8 (4) | - | - |
| winding to can, ankle | 0.2 (3) | 0.7 (11) | 21, resin, 15 g for 0.7 W/K | 1.0 |
| covers to room | 0.1 (0) | 0.3 (0) | - | - |
| winding to can, knee | 0.0 (0) | 0.1 (0) | - | - |
| can to frame, ankle | -0.1 (3) | -0.2 (11) | 8, greased bronze disc and pad, 12 g for 1.5 W/K | -1.2 |
| can to frame, knee | -0.2 (-0) | -0.7 (-1) | - | - |

## What each link is worth

Written by `python heat.py`; computed, nothing is built. Walker of 63 kg, level, 1.25 m/s, one hour, room 30 C, able-bodied push-off (1.51 Nm/kg): ankle winding 124 C, knee winding 104 C, frame 77 C. Degrees the **ankle winding** loses when one link alone gains 0.1, 0.5 or 2 W/K; knee winding in brackets.

| link | now W/K | +0.1 | +0.5 | +2 | whose |
|---|---|---|---|---|---|
| can to calf shell, ankle (sheet) | 0.03 | 9 (2) | 22 (6) | 30 (8) | drives, covers |
| can to inside air, ankle (fins, moving air) | 0.07 | 5 (1) | 14 (2) | 21 (3) | drives, air |
| frame to room (area, fins, or on through the foot) | 0.43 | 4 (3) | 16 (13) | 34 (27) | frame, foot |
| winding to can, ankle | 0.77 | 3 (0) | 11 (1) | 20 (1) | drives (potting) |
| can to frame, ankle | 0.71 | 3 (-0) | 11 (-0) | 20 (-0) | drives, frame |
| frame to foot | 0.10 | 3 (2) | 8 (6) | 12 (10) | frame, foot |
| frame to front and top covers | 0.00 | 3 (2) | 9 (7) | 16 (12) | frame, covers |
| inside air to room (vents) | 0.00 | 2 (2) | 7 (6) | 13 (11) | covers, air |
| frame to calf shell | 0.00 | 2 (1) | 5 (4) | 7 (5) | frame, covers |
| inside air to covers | 0.17 | 1 (1) | 4 (3) | 7 (6) | covers |
| covers to room | 0.75 | 0 (0) | 0 (0) | 1 (1) | covers |
| winding to can, knee | 0.77 | 0 (1) | 0 (5) | 0 (9) | drives (potting) |
| can to frame, knee | 0.72 | -0 (1) | -1 (5) | -1 (10) | drives, frame |

Heaviest walker below 120 C for the hour, at 1.51 Nm/kg (able-bodied) and at 1.2 (wearers of the Open Source Leg), and the three temperatures at 63 kg:

| change | 1.51 | 1.2 | ankle winding, knee winding, frame, covers, calf shell C |
|---|---|---|---|
| without resin and grease | 59 kg | 74 kg | 124, 104, 77, 40, 46 |
| drawn: resin and greased discs | 71 kg | 86 kg | 95, 87, 78, 39, 43 |
| drawn, but discs put in dry | 65 kg | 81 kg | 107, 95, 76, 40, 45 |
| drawn, second aluminium ring | 71 kg | 86 kg | 94, 87, 78, 39, 43 |
| + sheet, ankle can to calf shell, 0.5 W/K | 74 kg | 91 kg | 84, 81, 71, 38, 58 |
| + that sheet, frame to room 0.3 W/K more | 77 kg | 96 kg | 76, 73, 63, 37, 53 |
| + ankle to calf shell and knee to front shells, 0.5 W/K each | 77 kg | 95 kg | 77, 71, 64, 46, 54 |
| held off in today's room, nothing else | 60 kg | 76 kg | 121, 93, 76, 40, 46 |
| held off by 1 mm, nothing else | 58 kg | 72 kg | 134, 104, 74, 41, 48 |
| held off by 1 mm, stages on the calf shell | 58 kg | 73 kg | 132, 103, 71, 41, 56 |
| held off by 1 mm, ankle to calf shell 0.5, stages on the front shells | 70 kg | 84 kg | 94, 97, 62, 44, 63 |
| held off by 1 mm, ankle to calf shell, knee to front shells, 1 W/K each | 72 kg | 89 kg | 84, 67, 54, 49, 63 |
| held off by 1 mm, both drives to the front shells, 1 W/K each | 75 kg | 92 kg | 79, 73, 55, 58, 41 |
| held off by 1 mm, both drives to the front shells, ankle to calf shell too, stages on a plate in the wind, 0.4 W/K | 79 kg | 99 kg | 70, 68, 49, 53, 50 |
| drawn, with a small blower: 1 litre a second through the leg (assumed) | 78 kg | 96 kg | 76, 70, 62, 36, 38 |

A better path into the frame (greased discs) cools the windings and makes the frame hotter to the touch; a path into the calf shell cools both. The sum treats the calf shell as one temperature: that needs a metal or graphite sheet bonded inside it, since carbon laminate conducts badly along its face. The foot is counted in a shoe, 5 W/m2K over 450 cm2, joined to the frame by 0.1 W/K today: all assumed.
