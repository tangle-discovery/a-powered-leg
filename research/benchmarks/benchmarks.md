# What existing knees and ankles weigh, push and last

Measured structural tests are in `validation/structure/targets.md`. Published values, linked. "?" means we looked and did not find it. "Index" means search-engine text; the page itself was not opened.

| Device | Type | Mass, kg | Torque, N.m | Battery | Water | Noise | User limit, kg | Source |
|---|---|---|---|---|---|---|---|---|
| Ossur Power Knee (PKA01) | powered knee | 2.65-2.7 with battery | ? | 25 h normal use; 5 h 30 min charge; swappable | "IPX54" as printed | ? | 116 | [a], [b] |
| Ottobock Genium X3 | microprocessor knee, resistive | 1.71 | resistive only | about 5 days | IP68, salt and chlorine | 46-49 dBA walking | 150 | [c], [d], [e] |
| Ottobock Genium X4 | same | 1.60 | resistive only | ? | IP68 | ? | 150 | [f] |
| Ottobock C-Leg 4 | same | 1.25 | resistive only | about 2 days | IP68 on the current model | ? | 136 | [g], [d] |
| Ottobock Empower | powered ankle-foot | 2.15 at 27 cm | ? | "a full day" | ? | ? | 130 | [h], [i] |
| Open Source Leg | powered knee + ankle | 5.4 with batteries | 145 peak, 29 continuous, per joint | on board, ? h | none stated | ? | ? | [j] |
| Utah Bionic Leg | powered knee + ankle + toe | about 2.7, press (index); knee about 40 g under the Genium | ? | 2 x 6-cell 1200 mAh, about 53 Wh (computed at 3.7 V per cell). 7730 strides (15,460 steps) estimated | ? | ? | ? | [k], [l] |
| Vanderbilt, early | powered knee + ankle | 4.5 with foot and shoe | 90 knee, 100 ankle | ? | ? | ? | ? | [m] |
| Vanderbilt, generation 3 | same | 4.3 | 100 knee, 200 ankle with parallel spring | ? | ? | ? | ? | [n] index |
| UT Dallas leg | powered knee + ankle | 6.09 with batteries | ? | lithium polymer | none | ? | designed for 113 | [o] |
| Direct ball-screw knee | powered knee, research | 1.9 with battery and covers | 115 active, 146 passive | ? | ? | 45-53 dBA walking (room 42.5) | designed for 85 | [e] |

Earlier powered legs are put at 60-70 dBA and 3-4 kg per knee by [e].

## What this sets for us
- **Mass:** a powered knee plus ankle built from what is on sale is 2.65 + 2.15 = 4.8 kg. Beat that. A passive set starts from a 1.25-1.7 kg knee.
- **Noise:** the best powered knee is only 1.5 dBA louder than a Genium X3 on average. Target 50 dBA or less in the same walking test.
- **Water:** resistive knees are at IP68. No powered device here claims it. That is a gap worth taking.
- **Battery:** the Power Knee's 25 h is the bar. Resistive knees last 2-5 days, so the leg must stay safe to walk on when flat.

## Sources
a. https://media.ossur.com/image/upload/v1652832953/documents/AU/Forms/P-800339_Power_Knee_Flyer_AU_-_Digital.pdf ; IP code from https://media.ossur.com/image/upload/v1645657953/documents/AU/Brochures/P-800345_Power_Knee_Brochure_-_Digital.pdf
b. https://pmc.ncbi.nlm.nih.gov/articles/PMC12481835/ (2.7 kg)
c. https://www.ottobock.com/en-us/product/3B5-3-61070 (3.77 lb without tube adapter)
d. https://www.ottobock.com/en-us/professionals/prosthetics/lower-limb-prosthetics/microprocessor-knees
e. https://pmc.ncbi.nlm.nih.gov/articles/PMC13015942/
f. https://www.ottobock.com/en-au/product/3B5-4-61135
g. https://www.ottobock.com/en-au/product/3C88-3C89-3-22923 (without tube adapter)
h. https://www.ottobock.com/en-lk/product/1A1-2-61113 (the page gives the same mass with and without foot shell)
i. https://pmc.ncbi.nlm.nih.gov/articles/PMC9397861/
j. https://opensourceleg.org/hardware/
k. https://pmc.ncbi.nlm.nih.gov/articles/PMC9894662/ (an erratum exists; not read)
l. https://www.mech.utah.edu/bionic-breakthrough/ (index; the 2.7 kg figure is from 2019 press, before the 2022 paper)
m. https://pmc.ncbi.nlm.nih.gov/articles/PMC4051756/
n. https://clinicaltrials.gov/study/NCT03204513
o. https://pmc.ncbi.nlm.nih.gov/articles/PMC7720653/
