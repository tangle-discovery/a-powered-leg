# Structural test loads, level P5 (user up to 100 kg)

ISO 10328 and ISO 22675 are paywalled and we have not read them. Every value below comes from an open paper that restates the standard, or from search-engine text of an official preview ("index text": we could not open the page, so check it against a licensed copy). `loads.py` rebuilds `loads.json` and checks the geometry.
Confidence: **A** two or more independent sources, or one source plus an exact geometric check. **B** one source. **C** inferred by us. **-** not found.

## 1. Principal test, ISO 10328:2016

One force pushes along a straight line between a top and a bottom ball. The line misses the joints by set offsets, so one actuator makes compression, two-plane bending and a little twist. Condition I is early stance (heel loading). Condition II is late stance (forefoot loading).

| Force, N | I | II | Conf. | Source |
|---|---|---|---|---|
| Settling | 1024 | 920 | A | [1] table 3; I also [2]; II also [3] |
| Proof, 30 s, 100-250 N/s | 2240 | 2013 | A | [1]; I also [4]; II also [3] |
| Ultimate, lower level (ductile failure) | 3360 | 3019 | A for I, B for II | [3] gives 3360-4480; [5] gives 3360 / 3019. [5] calls the level "A60", which contradicts [1] and [3] |
| Ultimate, upper level (brittle failure) | 4480 | 4025 | A | [1]; I also [4]; II also [3] |
| Cyclic minimum | 50 | 50 | A | [4], [6] |
| Cyclic force F | 1330 | 1200 | A | [4] (I); index text of FDAmd 1 Table B.3 [7] (both) |
| Cyclic maximum used here | **1380** | **1250** | C | see below |
| Final static after cycling | 2240 | 2013 | A for I, C for II | [4]; II assumed equal to its proof force |

- **Range or peak?** [4] cycles from 50 to 1330 N. The amendment labels 1330 "F cr", which reads as a *range*, giving a peak of 50 + 1330 = 1380 N. We design to 1380 / 1250 N, the harsher reading by 4%.
- **Which ultimate level?** The ductile/brittle assignment is from [8] (ductile, ISO 15032 hip standard, 3360 N) and our reading of the names. Design to the upper level and the question goes away.
- **Cycles: 3 million, not 2 million,** for the principal test (A: [5], [9], [10]). The 2 million figure belongs to ankle-foot devices (A: [4], [11] at P4).
- Permanent set: 5 mm is quoted as the limit by [10] and [2b]. B: neither quotes the clause.

### Geometry (mm)

| Plane | Height u | I: f, o | II: f, o | Conf. |
|---|---|---|---|---|
| Top | 650 | 82, -79 | 55, -40 | A: [1]; II also [2b] |
| Knee | 500 | 52, -50 | 72, -35 | heights C, checked |
| Mid-shank | 290 | 10, -10 | 96, -28 | computed |
| Ankle | 80 | -32, 30 | 120, -22 | heights C, checked |
| Bottom | 0 | -48, 45 | 129, -19 | A: [1]; II also [2b] |

f is forward, o is outward (lateral). CAD: x = f, z = u, and y = +o on a left leg, -o on a right leg.

**How the knee and ankle rows were checked.** Total height 650 mm is published [2b]. We assumed knee 500 and ankle 80 and interpolated along the line. The index text of Table B.3 [7] prints four moments at cyclic force. Ours differ by under 1%:

| | printed, N.m | computed, N.m |
|---|---|---|
| I ankle, sagittal | -41.0 | -41.0 |
| II ankle, sagittal | 143.0 | 142.9 |
| I knee, frontal | 64.1 | 64.6 |
| II knee, frontal | 41.7 | 41.9 |

The row labels in that text are garbled; we matched the two knee values to the frontal plane because only that fits. The fit also shows that F acts *along* the line, so its vertical part is 0.964 F (I) and 0.993 F (II).

### Section forces (computed by `loads.py`)

Bend = resultant of the two planes. Axial is compression.

| Plane | Case | Axial, N | Sagittal, N.m | Frontal, N.m | **Bend, N.m** | Twist, N.m |
|---|---|---|---|---|---|---|
| Knee | I proof | 2159 | 112 | -109 | **156** | 0 |
| | I ultimate 4480 | 4318 | 225 | -218 | **313** | -1 |
| | I cyclic 1380 | 1330 | 69 | -67 | **96** | 0 |
| | II proof | 1999 | 144 | -70 | **160** | 13 |
| | II ultimate 4025 | 3997 | 288 | -141 | **321** | 25 |
| | II cyclic 1250 | 1241 | 90 | -44 | **100** | 8 |
| Mid-shank | I ultimate | 4318 | 43 | -45 | **62** | -1 |
| | II proof | 1999 | 192 | -57 | **200** | 13 |
| | II ultimate | 3997 | 384 | -113 | **400** | 25 |
| | II cyclic | 1241 | 119 | -35 | **124** | 8 |
| Ankle | I proof | 2159 | -69 | 64 | **94** | 0 |
| | I ultimate | 4318 | -138 | 128 | **189** | -1 |
| | I cyclic | 1330 | -43 | 40 | **58** | 0 |
| | II proof | 1999 | 240 | -43 | **244** | 13 |
| | II ultimate | 3997 | 479 | -86 | **487** | 25 |
| | II cyclic | 1241 | 149 | -27 | **151** | 8 |

By hand, II ankle ultimate: resultant offset = sqrt(119.9^2 + 21.6^2) = 121.8 mm; vertical force = 4025 x 0.993 = 3997 N; 3997 x 0.1218 = 487 N.m.

**What governs:** condition II at the ankle, 487 N.m with 4.0 kN. The knee sees 313-321 N.m in both conditions, but the frontal part is 218 N.m in I, so the knee side plates and bearings are governed by I. Sagittal moment sign: positive means the load passes in front of the plane, which extends the knee and dorsiflexes the ankle.

### A 2026 edition exists
Index text of the 2025 draft [12] says the bottom outward offset in II moves from -19 to **+19 mm**, and P3/P4 geometry merges into P5. `loads.json` carries this as `II_2026draft`: ankle bend 480 N.m instead of 487, twist 38 N.m instead of 25. We have not seen the published 2026 tables.

## 2. Separate tests, ISO 10328

| Test | Value | Conf. |
|---|---|---|
| Static torsion | 50 N.m about the long axis | B: index text of two papers applying ISO 10328 [13], [14] |
| Allowed twist | not found | - |
| Knee lock: proof, ultimate, cyclic | not found. The test exists [2] | - |
| Maximum knee flexion | not found. The test exists [2] | - |

Until someone reads the standard, we *assume* a locked knee must carry the full principal loads (I and II at the knee plane). That is a design choice, not the clause.

## 3. Ankle-foot test

| Item | Value | Conf. |
|---|---|---|
| Heel platform | 15 deg | A: [4], [11], [15] |
| Toe platform | 20 deg | A: same |
| Toe-out | 7 deg | B: [11] (1996 edition) |
| Static proof, each end | 2240 N | B: [4] |
| Static ultimate, each end | 4480 N upper | B: [4] |
| Cyclic, each end (ISO 10328 version) | 50-1330 N, 2 million cycles | A: [4] (forces B) |
| ISO 22675 tilt range | about -20 to +40 deg | B: index text of [16] |
| ISO 22675 tilt at first peak / valley / second peak | -15 / 0 / +20 deg | B: index text of ISO/TR 22676 |
| Stance time per cycle | 600 ms | B: [11] |
| ISO 22675 cyclic peak and valley forces, and their instants | not found | - |

For a rolling-foot simulation use this **assumed** profile: tilt -20, -15, 0, +20, +40 deg at 0, 150, 300, 450, 600 ms; force 0, 1330, 900, 1330, 0 N. The angles are sourced, the instants and the 900 N valley are ours. Table 10 of ISO 22675 would settle it.

## Sources
1. Socket strength study, conventional and 3D-printed, tables 2 and 3: https://pmc.ncbi.nlm.nih.gov/articles/PMC10443464/
2. Integrated powered hip-knee, P5 condition I proof test: https://pmc.ncbi.nlm.nih.gov/articles/PMC10215656/ ; 2b. Alignment coupling tested on ISO 10328 lever arms, 650 mm: https://pmc.ncbi.nlm.nih.gov/articles/PMC6453026/
3. Review of printed sockets: https://pmc.ncbi.nlm.nih.gov/articles/PMC9550041/
4. Low-cost dynamic foot developed with the ICRC, P5 static and 2 million cycles: https://pmc.ncbi.nlm.nih.gov/articles/PMC9075626/
5. Socket simulation: https://pmc.ncbi.nlm.nih.gov/articles/PMC12243106/
6. Same 50 N floor for the hip-joint standard: https://pmc.ncbi.nlm.nih.gov/articles/PMC11844763/
7. ISO 10328:2006/FDAmd 1, Table B.3 (index text only): https://cdn.standards.iteh.ai/samples/59134/6e18ef394c2641bda8ecb459fb27cff8/ISO-10328-2006-FDAmd-1.pdf
8. As [6].
9. Printed prostheses, Sierra Leone, "three million steps are required": https://pmc.ncbi.nlm.nih.gov/articles/PMC8129890/
10. Low-cost microprocessor knee: https://pmc.ncbi.nlm.nih.gov/articles/PMC10781202/
11. Cyclic test machine paper, ISO 10328:1996 angles: https://zenodo.org/records/19989187
12. ISO/DIS 10328:2025 (index text only): https://standardsdevelopment.elot.gr/drafts/7202
13. Monocoque printed prosthesis (index text only): https://doi.org/10.1108/RPJ-06-2021-0136
14. Spicule-inspired pylon (index text only): https://www.explorationpub.com/Journals/ebmx/Article/101347
15. Ramie-PLA foot: https://zenodo.org/records/16956923
16. Foot FEA methodology (index text only): https://www.mdpi.com/2076-3417/12/1/97
