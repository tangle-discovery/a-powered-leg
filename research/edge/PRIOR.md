# What was already known (searched 24 December 2026)

**Question:** when a person on an above-knee prosthesis is tripped or shoved and falls, which falls are the leg's fault, which the body's, and what would the leg need to know a tenth of a second earlier?

**How far I looked.** About 15 web queries in English and one in German, plus one Europe PMC query (75 titles read). Seven papers opened in full text and searched by passage: King 2024, Eveld 2022, King 2026 (Frontiers), Thatte and Geyer 2016, Beck 2023, Major 2020 and the PLOS ONE 2023 tripping simulation; Kim 2019 in part. Marked * below: abstract, search extract or a few passages only. Not reached: IEEE full texts, theses, Japanese and Russian sources, patents. A miss here is weak evidence.

| Piece of the question | What exists | What it leaves |
|---|---|---|
| Do they fall, and when? | Eveld 2022: six users, 26 sound-side trips, 15 falls; able-bodied people on the same rig: 0 of 214 (Eveld 2022), 0 of 190 (King 2024, citing King 2019), but King 2019 itself names one of its 190 that ended in the harness. King 2024: prosthesis-side trips, falls 64% early, 57% mid, 33% late swing (13 falls in 24). | Outcome per trip, no counterfactual |
| Whose fault, by observation | King 2024 names four knee deficits "based on experimental measurement and observation". Eveld 2022: sound-side falls went with age and swing phase, not with knee type; mid-swing recoveries "potentially attributed to the ability of the prosthesis user". Kim 2019 sorts reported falls by source from what users remember | Attribution by judgement or correlation. Nobody replayed the same fall with one side changed |
| Does a better leg stop them? | King 2026: a powered knee that lifts or lowers after a trip: "participants did not reduce their fall or failed recovery rate", though trunk motion improved | Three users, unbalanced trials; cannot say whether the leg was late, wrong, or irrelevant |
| Controller against controller, simulated | Thatte and Geyer 2016: optimised neuromuscular control beats impedance control on rough ground; its mid-swing response "neither replicates human responses nor averts falls". Thatte 2019 thesis*: poor phase estimation caused many falls under impedance control | Compares tuned controllers; gives no bound on what any controller could do, and does not swap the body |
| When must help arrive? | van den Bogert 2002*: response time matters more than walking speed for older adults' trips (inverted pendulum). Beck 2023: ten people standing; ankle torque starting 68 ms after the floor moved raised the balance threshold 9%, the same torque at 171 ms did not. The body's own moment starts at about 130 ms. PLOS ONE 2023 (reaction moments, hip exoskeleton, tripping simulation): onsets 0 to 210 ms after clearing the obstacle, "considerable tolerance to the assistance onset time" | Able bodies, no prosthesis, help after the event. The last two disagree about whether earliness matters |
| Knowing beforehand | Major 2020: below-knee users warned of the moment of a sideways pull (human trial): timing knowledge had no influence on the push-phase displacement. Thatte 2019*, Gordon 2019*, Xing 2025*: legs that see or infer an obstacle and lift over it | Warning given to the person, or used to avoid the trip. Nobody varied how early the *leg* knows and counted falls |
| Detection today | Zhang 2011*: foot acceleration detects a stumble 140 to 240 ms before the "critical timing of falling". King 2026: detection plus a 20 ms look before choosing lift or lower | Lead before the fall, not before the disturbance |
| Theory | Viability and capturability (Zaytsev, Wolfslag and Ruina 2018*): in simple models, if a fall can be avoided at all, two steps are usually enough | Not computed for a body whose two legs belong to different owners |

**Verdict.** The parts are answered; the whole was not found answered. What is left, sharpened:

1. For one and the same fall, is there *any* action of the knee and ankle alone, inside their limits, that saves it while the body does exactly what it did? And any action of the body alone?
2. How does the first fraction change when the leg's knowledge starts 25, 50, 100 or 200 ms sooner?

King 2026 is a warning for our own expectations: in people, a better knee response did not yet lower the fall rate.

Links: PMC11245817, PMC9502957, PMC13265269, PMC13071851, PMC4854805, PMC9942996, PMC7357748, PMC10169237, PMC3192236, PMC6405319 (PubMed Central); van den Bogert et al., J Biomech 35(2):199-205; Zaytsev et al., IEEE T-RO 34(2):336-352; Thatte, CMU thesis 2019.
