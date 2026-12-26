# Outside measurements our solvers must reproduce

Run both CalculiX and FEniCSx on Target 1 and Target 2 before trusting them on the leg. `hand_check.py` gives the hand answer for each. We found **no** open paper giving a metal pylon with stated wall, alloy, load and measured deflection, so each target has a gap, named below.

## Target 1 (best): printed sandwich beam for a prosthetic foot, stiffness
Source, open: https://pmc.ncbi.nlm.nih.gov/articles/PMC9865767/ (figure 1a, 2a; tables 2, 3, 6, 7). Everything here is **published** unless marked.

- **Geometry:** 200 long x 40 wide x 13.6 mm deep. Skin all round: four rings of 0.4 mm = 1.6 mm. The two 200 x 13.6 faces are closed by two 0.2 mm layers each at +-45 deg. Triangular infill (T45): 3.09 mm side, 0.4 mm wall. Rectangular infill (R20): cell size in their figure 2b, not copied here.
- **Material:** Onyx: E1 2400, E2 = E3 1700 MPa, G12 = G13 190, G23 658 MPa, nu12 0.29, nu23 0.35. As a smeared core: T45 E1 400, E2 419, G12 109 MPa, nu 0.318; R20 E 23, G12 45 MPa, nu 0.476.
- **Load:** three-point bending through the 13.6 mm depth, ASTM D7264, 2 mm/min, five specimens per group. Maximum strain about 0.3%, so linear elastic is right. Mid-span travel 1.0 / 0.65 / 0.3 mm at span 160 / 120 / 80.

| Span, mm | T45 measured, N/mm | Hand | R20 measured, N/mm | Hand |
|---|---|---|---|---|
| 80 | 864 +- 91 | 877 (+2%) | 734 +- 102 | 636 (-13%) |
| 120 | 304 +- 33 | 305 (0%) | 263 +- 41 | 242 (-8%) |
| 160 | 136 +- 16 | 137 (+1%) | 116 +- 19 | 114 (-2%) |

(+- is one standard deviation. The authors' own 3D FE: T45 927 / 332 / 150, R20 774 / 281 / 126.)

- **Pass:** T45 within one standard deviation (about 11%) at all three spans, and the two codes within 3% of each other on the same model.
- **Weak points:** moduli are a datasheet and a cited paper, not measured on these beams. Roller diameter and machine compliance are not given. It tests bending, shear and layered materials, *not* metal, contact, bolts or plasticity. It is a foot coupon, not an ISO 10328 load.

## Target 2: commercial 30 mm aluminium pylon bent at P5 condition II, strength
Source, open: https://pmc.ncbi.nlm.nih.gov/articles/PMC10443464/ (tables 2 and 4B, figures 3 and 5D). This is a real prosthetic part under the real load line.

- **Set-up (published):** 18 sockets; those in condition II at P5 offsets, top (55, -40), bottom (129, -19). Below the socket: titanium pyramid 5R54, 23.2 cm aluminium pylon, titanium tube clamp 4R52. Rate 100-250 N/s to failure. A photograph shows the tube curved smoothly just above its lower clamp, with no fracture.
- **Measured failure load, pylon-only failures:** 4581, 4384, 4434, 4340 N: **mean 4435 N, standard deviation 105 N (2.4%), n = 4**. Two more failed with the pylon bent and the socket cracked: 4707 and 4355 N.
- **Tube:** 30 mm outside diameter. 232 mm is the catalogue maximum height of Ottobock 2R50 (155 g), so we take it to be that part (**inferred**). The paper also names 2R37, a titanium part; its photograph and text both say aluminium.
- **Wall (inferred): 1.7-2.0 mm.** The long version 2R49 is 200 mm longer and 85 g (catalogue) or 100 g (US shop page) heavier. At 2.80 g/cm3 that is 152-179 mm2 of metal. Both listings were read as search-index text only.
- **Hand answer:** at the section 60-130 mm above the bottom plane the moment is 513-546 N.m with 4.4 kN. A fully plastic tube then needs a flow stress of **325-401 MPa**. That sits between 6061-T6 (about 276 MPa yield, handbook, not checked here) and 7075-T6 (about 503 MPa, same caveat).
- **How to use it:** run an elastic-plastic tube at both walls and find the flow stress that collapses at 4435 N. **This is a calibration, not a blind prediction, because the alloy and wall are not published.** Its real value is the check on load line, large deflection and collapse shape: hand and both codes must agree on the collapse load at equal wall and flow stress within 5%.
- **To settle it:** buy or measure one 2R50 (wall, hardness), or find its drawing.

## Reserve
| Test | Measured | Why it is weaker |
|---|---|---|
| Ramie-PLA foot, 780 N heel at 15 deg, 715 N toe at 20 deg. https://zenodo.org/records/16956923 | deflection 14.28 mm heel, 15.04 mm toe; strain-gauge stress 12.72 and 20.09 MPa | authors' own FE misses by -27% and -8%; keel thickness and shape are not tabulated |
| Alignment coupling on 650 mm ISO lever arms, condition II. https://pmc.ncbi.nlm.nih.gov/articles/PMC6453026/ | 1.54, 2.56, 4.49 mm at 800, 1750, 3500 N | includes rig, clamps and bolted joints; disc sizes not given. Useful as an order of magnitude for a whole assembly |
| Nylon and aluminium pylons, 30 mm OD, 16.3 and 25.1 mm bore. https://doi.org/10.1080/03093640108726602 | nylon 10.9 times as flexible | index text only; the stiffness figures are garbled. **Would become the best metal target** if someone reads the paper |
| Low-cost composite foot, P5. https://pmc.ncbi.nlm.nih.gov/articles/PMC9075626/ | loaded to 4480 N at both ends with no failure seen, permanent set under 5 mm toe, 2 mm heel; a second, new foot ran 2 million cycles | pass/fail only |
