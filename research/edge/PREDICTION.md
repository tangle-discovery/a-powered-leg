# Prediction, written before any disturbed run (24 December 2026)

Nothing here has been run on a trip or a shove. The only runs so far are undisturbed walking, to show that the hooked copy of the walker is bit-identical to the committed one (`plumbing.mjs`). Known beforehand and therefore not predicted: the baseline table in `decisions.jsonl` (00:17Z), and the report that today's able walker falls in most trips and has had no recovery tuning.

Walker: `page/src/walker.js` as of commit f655af9. Repeat on a later one with `./all.sh <commit>`.

## What counts
- **Survived**: the standing rule. 10 s later not fallen and within 0.25 m/s of the asked speed.
- **A fall we may argue about**: the person would have walked on if left alone, falls, and falls again in at least 7 of 8 slightly different versions (force ±5%, moment ±10 ms; block moved ±5 mm, height ±5 mm). Anything else is a coin toss and is left out, and counted.
- **Sample**: 48 falls of the powered-leg walker, 12 of each kind: trip of the prosthetic foot, trip of the sound foot, shove from behind, shove from the front (100 to 300 N for 0.2 s at 1.1 m). Bodies of 60 to 100 kg, 1.6 to 1.9 m, strength 0.8 to 1.2, amputated-side hip 0.55 to 0.85 of the sound one, walking 0.75 to 0.85 m/s.

## Blame, defined so that an opponent can accept it
Replay the same fall from the same instant. Open only one side's joint torques to a search, on top of its present controller; leave the other side's controller exactly as it was.
- **Leg side**: prosthetic knee and ankle, inside the motors' torque and speed, starting 50 ms after the event.
- **Body side**: both hips, sound knee, sound ankle, inside human strength and its loss with speed, starting after that person's reflex delay (70 to 120 ms), rising with a 50 ms activation lag.
- **Saved** means the fall is survived *and* the same fixed action also survives at least 3 of 4, then 6 of 8 fresh slightly different versions. A lucky flip does not count.
- Verdict: **leg's** (only the leg's side can save it), **body's** (only the body's), **either's**, **together** (only both at once), **no rescue found**. The last is not "doomed": a search cannot prove that.
- Same search, same 16 numbers, same 120 tries per side, and a second independent attempt for each side that failed.
- **Luck control**: the same search with the leg allowed only 5 N m. Whatever that saves is chaos, not control.

These searches see the whole future of one fall. They are therefore a **clairvoyant ceiling**, reported separately and never as what a leg or a person could do.

**The fair comparison is causal.** One reflex per kind of fall, sees only delayed signals (leg 10 ms after onset is noticed at 50 ms; body its own reflex delay and activation lag), tuned with 120 tries on 8 training falls, counted on the 12 held-out falls of that kind and on 6 disturbances the walker already survived (does it do harm?). Versions: leg with its own sensors; leg that also knows the trunk's lean, its rate, and body speed; both again when told of the event, and its kind, 100 ms sooner; and a body reflex with the same budget.

**Early warning**: for falls the leg cannot save, open its window 25, 50, 100 and 200 ms sooner. Each is one new attempt, so it is compared with the plain second attempt, not with nothing (exact McNemar test on pairs). Also: limits off (three times torque and speed, no delay). Trips avoided outright are counted apart from trips recovered.

## The validity gate
Published rig (King 2019, Eveld 2022, King 2024): 16 kg block, 12.5 cm long, 7.5 cm high, anywhere in swing; able people 1.1 m/s, 0 falls in 190; above-knee users 0.8 m/s, 15 of 26 (sound side), 13 of 24 (prosthesis side). We run 40 such trips each for the able, passive and powered walkers, both sides, swing 10 to 79%.

Not matched: the block here is fixed to the floor and exactly as long, but is raised when the foot is higher than 5.5 cm so that it always catches; real late-swing blocks could be cleared. No treadmill belt, no harness (published "fall" is half of body weight held by it), no side-stepping or swinging the leg round (King's third user recovered that way), no hands on rails, one plane, no age or fear. Pushes have no published match.

- **Gate 1, reflexes.** Able walker survives at least 90% (36 of 40).
- **Gate 2, body.** Able survivals plus able falls that the clairvoyant search with human limits can save reach at least 90%.
- **Gate 3, users.** Passive walker falls in 35 to 75% (published 56%, 28 of 50).

If gate 1 fails: no sentence about how often people's legs are to blame, and the causal results describe this walker only. If gate 1 fails and gate 2 holds: the ceiling may still be used, as a statement of what the mechanics allow. If both fail: the model describes itself; the method and the re-run command are what is left.

## What I expect
| | Expected | I am wrong if |
|---|---|---|
| Gate 1, able survival | 40%: **fails** | 90% or more |
| Gate 2 | 80%: narrowly fails | 90% or more, or under 60% |
| Gate 3, passive falls | 80%: fails | within 35 to 75% |
| Luck control saves | under 10% | over 20%: then blame by rescue means little here |
| Ceiling, leg alone saves | 35% of 48 | under 15% or over 60% |
| Ceiling, body alone saves | 65% | under 45%, or not above the leg |
| Verdicts | leg's 8%, body's 35%, either's 30%, together 10%, none found 17% | leg's alone over 25% |
| Leg alone by kind | own-side trips 55%, sound-side trips 35%, shoves 25% | shoves at or above own-side trips |
| Limits off, among falls the leg failed to save | at most 10 points above a second attempt | 25 points or more |
| 100 ms sooner, own-side trips | +30 points above a second attempt, most of it by not tripping at all | under +10 |
| 100 ms sooner, shoves and sound-side trips | under +10 points | +25 or more |
| Causal, held out: leg with own sensors | 10% | over 30% |
| Causal: body reflex, same budget | 25% | at or below the leg |
| Causal: telling the leg the body's lean and speed, against telling it 100 ms sooner | the body's state is worth more | the reverse, or neither worth 5 points |

**The bet in one sentence:** outside trips of its own foot, a leg that falls short does so because it does not know what the body above is doing, not because it hears of the trouble a tenth of a second late.

## Why I might be wrong
- **King 2026**: a powered knee that lifted or lowered after a trip improved the trunk's motion in three users and did not lower their failed recoveries. If the leg's part is that small, my 35% ceiling for the leg is a clairvoyant's dream and the causal leg will save nothing.
- **Beck 2023**: in standing people the same ankle torque helped at 68 ms and not at 171 ms; the body's own moment starts near 130 ms. That is my bet turned round: a tenth of a second was the whole difference. If it holds for walking, the lead curve will rise for shoves too.
- The hips were given assumed strengths and the pushes no published match.
- 48 falls give intervals of about ±14 points overall and ±27 points per kind. Differences by kind smaller than that will not be claimed.

## Stopping
Pilot: seed 501, 1 fall per kind, only to find faults and time it; never pooled. Main: seed 7301. If the shared machine is too slow, the ceiling stops after a whole round of four kinds, by the clock and without regard to results, and says so. Changes to the rules after this commit are listed in README with the reason.

*Correction, 24 December 2026, text above left as written:* "0 of 190" is what King 2024 says of King 2019. King 2019 itself, read since, names one: of its 190 stumbles two were set aside, "the other due to the subject falling during the attempted recovery", caught by the harness. Eveld 2022 counts none in 214. So people fell in one of 190 at most, and the gate does not change.
