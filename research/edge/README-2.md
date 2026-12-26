# Lock, give way, or let go?

Once a fall is certain, what should an artificial knee do? J. Hanausek (Prague, 1917) let it give way slowly, for falls over the toe. **Forward falls like his we cannot answer: there our body does not land as people do. For backward falls we can say this, about the hips only.**

| 40 backward falls, from the moment no rescue was found (0.9 s before landing) | Hips at the floor, m/s | Change against stepping on | Mistaken for a fall: people thrown, of 60 |
|---|---|---|---|
| Keep stepping (the present rule) | 2.82 | | 1 |
| Lock | 3.27 | **+0.45** (0.22 to 0.69) | 2 |
| Give way at 120 N m | 3.15 | +0.33 (0.08 to 0.58) | 2 |
| Give way at 60 N m | 3.07 | +0.25 (0.00 to 0.52) | 2 |
| Give way at 25 N m | 3.01 | +0.19 (-0.10 to 0.45) | 4 |
| Let go | 2.80 | -0.02 (-0.37 to 0.32) | **11** |
| Kneel on purpose, with the motor | 1.46, in the 27 that landed on the hips | -1.31 (-1.75 to -0.80) | **42** |

Last column: 60 other people who were recovering; one of them fell later on his own. The rule was switched on at their most dangerous instant and taken back after 0.3 s. Kept for good it threw all 60, except give way at 25 (44).

**Of the three, locking lands hardest and letting go softest** (0.47 m/s apart, 0.23 to 0.74). But letting go is no softer than stepping on, and it is the dearest of the three when the leg is wrong. So in this model: keep stepping to the end.

**The gap comes from the leg in the air.** With weight on the artificial leg at that moment (23 falls) the knees land nearly alike: locked 3.20, let go 3.10. Without weight (17 falls): 3.36 and 2.39. A second reader ran the 40 falls again on the page's present walker (eff4d59, `../eighty/edge-2-replay.json`): stepping on 2.82, let go 2.88, 120 N m 3.10, locked 3.15. The order holds; locked against let go shrinks to 0.27, again from the unloaded falls.

**Why.** Falling backward, the weight is behind the heel and hardly asks the knee to bend. At 120 N m the knee bent 30 degrees further in 1 fall of 40; at the median not at all. Giving way slowly was a lock by another name.

**When is a fall certain?** Later than we thought. These reflexes were beaten from the moment of the shove, but a body that knew the future was still saved in 12 falls of 12. An alarm that a leg could have (false in 4 of 60 recoveries) sounded in all 40 falls while a rescue was still possible, at the median 0.9 s before the last one. That alarm is worth another step, not a soft landing.

**Kneeling** is the one rule that, from that moment, beat the present one by the test we had set. We do not recommend it: 26 of 40 came down on the artificial knee, a landing our gate does not cover, 13 never put the hips down within 4 s, and it is by far the dearest mistake. Switched on only at the walker's own "I am falling" flag, 0.3 s before the floor, it slowed the hips by 0.43 and sped up the head by 0.78; the other rules then changed the hips by 0.12 at most.

**Predicted and got** (PREDICTION-2.md). Hips pass the gate both ways: wrong, backward only. Head fails forward and passes backward: the reverse. Certain 0.45 s before landing: 2.3 s. Resistance lands softer than letting go: the reverse. An unloaded leg makes no difference: it makes nearly all of it. Lock 15%, let go 70% thrown when wrong: 3% and 18% if handed back, all if not. The bet was half right: be slow to call the fall. Its other half, then give way against strong resistance, was wrong.

**How it could mislead.** One plane: nobody turns onto a side. No soft tissue, so speeds and not injuries. Heads land at 5.7 m/s against 2.9 filmed, so nothing is claimed about heads. Arm and hip strength assumed. The body needed one repair before it landed like people, and the walker staggers longer than they do (2.3 s from shove to floor; filmed 1.3). "No rescue" means none in 120 tries. Falls after a shove at the chest only. Seven rules at four moments were looked at; only the table above answers the question.

**For somebody with a lab.** Robinovitch's mattress test (2004), healthy people on a bent-knee adapter, released backward, knee set to locked, damped or free without telling them. Measure hip speed.

Files: `results-2.json`, `runs/8f061c8-soft/`, `four-knees.svg`, `exhibit-2.json`. Again on another walker: `./all2.sh <commit>`.

## Changes since the prediction (4bace8d)
1. 02:24 UTC, before any knee rule was run. The gate was too kind. Backward falls of the able walker passed on pelvis speed, but I watched one: the body sinks onto its heels, its braced legs act as springs and throw it up 30 cm, and it lands on its head. In the first 20 the head landed first every time. The filmed people struck the pelvis in 25 falls of 25 and the head in 12. So:
   - **Stricter gate, on top of the old one.** The hip may not bounce more than 10 cm before the pelvis lands in more than 10% of falls. In backward falls the pelvis must land before the head in at least half. If the head lands in more than 67% of falls (the upper 95% limit of 12 in 25), nothing is claimed about the head in that direction.
   - **One repair of the body, tried once** (`SOFT=1`): after the walker's own fall flag, hips brace against the trunk instead of the floor, and hips, sound knee and joint stops only brake; they give no energy back. The prosthetic knee keeps its rule. If the repaired body fails the stricter gate in a direction, there is no answer for that direction. Both bodies' gates are published.
2. 02:45 UTC, gates read, still before any knee rule. Repaired body: backward falls pass (40 falls: pelvis 2.39 m/s, first to land in 35, no bounce), except for the head (5.7 m/s, lands every time): nothing is claimed about heads. Forward falls fail (8 falls before the clock: pelvis 0.67 m/s; the body lands on its knees and hands and settles). **So the question is answered for backward falls and the pelvis only.** The alarm is therefore learned on shoves from the front only (60 falls, 60 recoveries), and the price of being wrong is counted on 60 people who recover from such shoves.
3. 02:53 UTC, after seeing the first 4 falls and 12 recoveries, and because of them. (a) A rule switched on early often turns a backward fall into a forward one, which the gate does not cover: pelvis speeds are compared only where both landings are backward, and the turned ones are counted. (b) Added, exploratory: the price again with the knee handed back after 0.3 s, because a rule kept for good made 12 of 12 people fall, which says only that nobody walks on a knee that never lets go.
4. 03:03 UTC, after seeing the table. In backward falls the head failed the gate, so a rule can no longer win through the head. It can still lose through it.
5. 03:05 UTC, after seeing that the clairvoyant body of `run.mjs` still saved 12 of 12 falls from the "certain" instant and from the 5% alarm. So "certain" was not certain; it only meant that these reflexes would fail. Added for all 40 falls: **past saving**, the first instant from which 120 tries of that body find no rescue (bisection between the 5% alarm and the walker's own flag), and every knee rule again from there. Guess before running it: past saving comes 0.9 s before the pelvis lands; from there locking lands 0.2 m/s faster than now, letting go 0.3 slower, kneeling 0.6 slower. The machine is slow tonight: this part stops at 03:50 UTC with whatever falls are done, taken in order of person number from both ends.
6. 03:38 UTC, writing up. All 40 falls were done by 03:35, so nothing was cut. Two exploratory additions: every rule against lock, and how far the knee bent. PREDICTION-2.md says that "A. J. Hanausek asked it" and points to `frontier.jsonl`: he was J. Hanausek, he gave an answer, and the row is in `craft.jsonl`. The knee rules also ran at the "certain" instant and at the 5% alarm as planned (in `results-2.json`); since those falls could still be saved, they do not answer the question. At the alarm locking and giving way at 60 or 120 again landed about 0.45 harder.
7. 03:41 UTC, a check on the page's own walker (eff4d59), which now has the same repair built in: 42 backward falls, hips at 2.40 m/s, before the head in 36, no bounce, head 5.6. It passes and fails where ours did. We did not run the knee rules on it; the second reader did (above).
8. 03:53 UTC, after the second reader's check: loaded and unloaded legs, planned and computed but left out of the first version of this page, are now in it.
