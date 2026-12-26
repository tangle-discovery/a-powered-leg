# Walking loads for the knee and ankle

`gait.json` gives 101-point curves for level walking at 0.8, 1.25 and 1.6 m/s, stairs up and down, and one trip. Reference user: 100 kg, 1.80 m. Values are per kg, so multiply by 100.
`from model import gait; gait(mass, speed, 'level', prosthesis=PROSTHESIS)` gives any other person or speed.

![model against data it never saw](../../validation/gait/level_vs_heldout.png)

## Use these numbers
Computed by `build_gait_json.py` (per-person SD in `gait.json`). Whole-leg values for 100 kg, able-bodied segment masses.

| case | stride | knee moment, peak extension | ankle moment, peak | knee work + / - per stride | ankle work + / - per stride | knee power, min / max | ankle power, max |
|---|---|---|---|---|---|---|---|
| level 0.8 m/s | 1.53 s | 33 Nm | 135 Nm | 3 / -13 J | 31 / -13 J | -48 / 14 W | 216 W |
| level 1.25 m/s | 1.13 s | 56 Nm | 151 Nm | 7 / -24 J | 40 / -11 J | -98 / 44 W | 372 W |
| level 1.6 m/s | 0.97 s | 82 Nm | 160 Nm | 13 / -36 J | 46 / -8 J | -151 / 79 W | 477 W |
| stairs up, 17.8 cm | 1.19 s | 122 Nm | 118 Nm | 81 / -13 J | 50 / -3 J | -74 / 379 W | 288 W |
| stairs down, 17.8 cm | 1.06 s | 111 Nm | 120 Nm | 4 / -118 J | 17 / -85 J | -475 / 36 W | 214 W |
| trip, one person traced | - | 165 Nm | 144 Nm | not a cycle | not a cycle | -478 / 141 W | 362 W |
| **trip, published mean of 7** | - | **210 Nm (SD 40)** | 153 Nm (SD 20) | | | | |

The prosthesis masses (assumed: foot 1.0 kg, shank 3.2 kg) change the peak moments by at most 4% and level knee braking work from 24 to 20 J. The curves are in each case's `prosthesis` block.

**The trip sizes the knee, not the stairs.** Its vertical ground force is 19.6 N/kg (SD 2.5), about twice body weight.

## Margins to add
These come from the comparison below, and they matter for sizing.
- **Knee braking in late swing: at least double it.** The model gives 0.9 W/kg at 1.25 m/s. Two other laboratories measured 1.5 and 1.8 at that speed. Three people on a semi-powered prosthetic knee reached about 2 to 3.4 at 1.0-1.2 m/s.
- **Ankle moment: allow 15% above the model**, then person-to-person spread (SD up to 0.28 Nm/kg at 1.25 m/s).
- **Ankle energy: the model is generous.** It gives 0.39 J/kg of push-off work at 1.25 m/s (75 kg, 1.75 m user) where others measured 0.33 and 0.25. It gives 0.11 J/kg of absorbed work where others measured 0.21. So battery estimates come out high and spring storage comes out low.

## How it works
1. `extract_lencioni.py` reads 560 level strides from 29 adults (published, measured).
2. Segment motion, ground force and its moment about the ankle are regressed on speed/sqrt(g x height) at every percent of the stride, with each person weighted equally.
3. `idyn.py` turns those into joint moments by Newton-Euler inverse dynamics of foot, shank and thigh. Level moments are computed, not interpolated.
4. Power is moment times joint speed. Centre of pressure comes from the ankle moment of the ground force.
5. Stairs are not predicted from a model of the body. They are the published mean of 14 people up and 15 down. Inverse dynamics only adds the effect of a different leg mass and recovers the centre of pressure.

**Check on the mechanics** (`calibrate.py`, `data/joint_centres.json`): against the moments Lencioni published for the same strides, median error is 0.09 Nm/kg at the ankle (r = 0.99) and 0.12 at the knee (r = 0.94) in level walking. The hip is weaker (0.17, r = 0.92) and is not for design. This is not an independent test: two joint-centre offsets (16 mm ankle, 7 mm knee, forward of the skin markers) were fitted to it. Mean vertical force over two legs comes to 0.987 to 0.998 of body weight.

## Against data it never saw
`validation/gait/validate.py`. Level: Reznick 2021 (10 people), Molinaro 2024 (15), Nuckols 2020 (8). "Typical person" is how far one member of those groups sits from their own group's mean, so it is the error a perfect mean model would still show. Ranges run across seven speed and dataset pairs.

| level walking | RMS error | typical person | peak error | inside 1 SD | inside 2 SD |
|---|---|---|---|---|---|
| knee angle | 3.4 to 5.6 deg | 3.0 to 4.7 | -11 to -7% | 62% | 84% |
| ankle angle | 4.1 to 7.5 deg | 1.5 to 3.1 | -38 to +86% | 29% | 57% |
| knee moment | 0.05 to 0.21 Nm/kg | 0.06 to 0.10 | -45 to +19% | **19%** | 47% |
| ankle moment | 0.11 to 0.22 Nm/kg | 0.07 to 0.14 | -14 to +5% | 38% | 64% |
| knee power | 0.20 to 0.69 W/kg | 0.13 to 0.28 | **-55 to -30%** | 38% | 77% |
| ankle power | 0.35 to 0.96 W/kg | 0.14 to 0.31 | -8 to +35% | 55% | 81% |
| vertical force | 0.34 to 1.35 N/kg | 0.27 to 0.48 | -7 to +5% | 56% | 79% |
| centre-of-pressure travel (Reznick only) | 9 to 10 mm | 9 to 10 | +2 to +10% | 62% | 100% |

A mean curve drawn from the same population would sit inside 1 SD nearly everywhere. This one does not. **It is good for peak ankle moment and ground force, fair for shape, and poor for late-swing knee power.**

Why it misses:
- **Timing.** The model's push-off comes 2 to 4% of a stride early. The build data were taken walking over ground, the others on treadmills. Sliding the ankle moment by 3 to 3.5% cuts its error against Molinaro from 0.19 to 0.07 to 0.09 Nm/kg.
- **Zero of the ankle angle.** Laboratories define neutral differently. Removing the constant offset brings the Reznick error from about 7.4 to 2.7-3.1 deg.
- **Slow walking.** At 0.8 m/s the stride is 15 to 21% too long.
- **Laboratories disagree.** At 1.2-1.25 m/s, published mean peak ankle moment is 1.53, 1.63 and 1.67 Nm/kg.

Stairs, against other laboratories: knee moment error is 0.25 Nm/kg up and 0.12 down against Lencioni's stance phase, with peaks +11% and -2%. Knee angle error is 15 deg up and 7 deg down against Reznick's 30 degree stair, largely from later toe-off and a different stair. See `stairs_vs_independent.png`. **This is weaker evidence than the level test:** the first stair model was built on Lencioni, missed knee angle by 16 to 23 deg because that staircase has only two steps, and was replaced with Molinaro after seeing the miss.

An alternative joint centre (`--offset anatomical`) lowers the Reznick errors but raises the ankle error at Molinaro. It was not adopted, because choosing it now would use up the held-out data.

## Known, computed, assumed
- **Published, measured:** level motion and force (Lencioni), stairs (Molinaro), trip angles and moments (King), 18 cm step (Lencioni), 17.8 cm step (Molinaro).
- **Computed:** all level moments and powers, all centres of pressure, stride time.
- **Assumed:** prosthesis masses (settled by the CAD); stair run 0.28 m, pelvic tilt 10 deg, ankle height 95 mm; the trip's ground-force shape; the traced person's mass, 63 kg, inferred from their normal ankle peak.
- **The largest assumption:** a prosthesis user walks like an able-bodied person. They mostly do not. Three people with above-knee amputations kept the knee nearly straight in stance and needed almost no knee extension moment ([figure](../../validation/gait/amputee_knee.png)). A powered knee may restore stance flexion or may not; only a trial settles it.
- Molinaro's participants wore a powered hip exoskeleton, which may have altered their stair and held-out curves. No open data for this without one was reachable.
- Level speeds outside about 0.6 to 2.0 m/s are extrapolation. The model knows nothing about ramps, turning, standing up or socket loads.

## The trip
A foot caught at 74% of the stride, then lifted over the obstacle ("elevating"). Angles and moments were read from the vector artwork of King's Figures 6 and 9 with `extract_king.py`. It is **one able-bodied person, one trip**, spanning two normal strides. The ground force is assumed in shape and scaled to the published group peak. For strength use `group_peaks_recovery_stance`, not the traced curve.

## Rebuild
`python build_gait_json.py`, then `python ../../validation/gait/validate.py` and `work.py`. Set `OMP_NUM_THREADS=1`; about two minutes on a busy machine. The reduced data are in `data/`; the `extract_*.py` scripts rebuild them from the originals.

## Sources and licences
| data | used for | licence |
|---|---|---|
| Lencioni 2019, Sci Data 6:309, [paper](https://doi.org/10.1038/s41597-019-0323-z), [data](https://doi.org/10.6084/m9.figshare.c.4494755) | build, level | CC0 |
| Molinaro 2024, [Zenodo 10849318](https://zenodo.org/records/10849318) | build, stairs; held out, level | CC0 |
| Reznick 2021, Sci Data, [paper](https://doi.org/10.1038/s41597-021-01057-9), [data](https://doi.org/10.6084/m9.figshare.c.5175254) | held out | CC0 |
| Nuckols 2020, PLoS ONE 15:e0231996, [Zenodo 3986714](https://zenodo.org/records/3986714) | held out | CC0 |
| King 2019, J NeuroEng Rehabil 16:69, [paper](https://doi.org/10.1186/s12984-019-0527-7) | trip | CC BY 4.0; curves traced and rescaled |
| Marsh 2026, [Zenodo 18675888](https://zenodo.org/records/18675888) | prosthesis users | CC BY 4.0; averaged per trial |
| de Leva 1996 segment data, via [BMClab](https://github.com/BMClab/BMC) | segment masses | published values; foot length 0.15 x height and thigh length 0.245 x height assumed |
