# Second question, predicted before its first run (24 December 2026)

**Once a fall is certain, should an artificial knee lock, give way slowly, or let go?** A. J. Hanausek asked it in Prague in 1917 (`frontier.jsonl`, craft-2-let-it-fall). Walker: 8f061c8.

## What is already known
- **For exoskeletons, answered in simulation.** Khalili, Borisoff and Van der Loos (2017, abstract): falling backward with locked joints against the best joint moves: no head impact, and hip impact speed down by more than 50%.
- **For sound legs, answered in people.** Robinovitch 2004 (abstract): 23 young women falling backward; squatting on the way down cut impact speed by 18%, and helped less the later it began. Qiao and Yang 2020 (abstract, simulation of limp bodies): leg joint stiffness moves hip impact speed between 0.35 and 3.36 m/s and head speed between 2.65 and 7.88 m/s.
- **For artificial knees, not found.** King 2024 and the makers write about preventing the fall. Two exoskeleton patents claim softened falls (EP3377278, EP2985009, seen as search extracts). Reach: eight English searches, one German, eight Europe PMC queries, abstracts only. No knee maker's fall manual or patent class was combed. A miss here is weak evidence.
- **Known to me from our own work**, so not foresight: `craft/fall.json`, unpowered leg after trips: hands hit slower and the head faster with a free knee (5.2 against 2.9 m/s). I have run nothing for this question yet.

## Gate: does this body land as people do?
Choi, Wakeling and Robinovitch 2015 (abstract): 25 real falls filmed in care homes, vertical speed at impact: pelvis 2.14 (SD 0.63), head 2.91 (0.86), hand 2.87 (1.60) m/s; young people in the laboratory about 16% faster at the pelvis; head struck in 12 of 25.
Allowed for our **mean**, from one SD below the filmed mean to one SD above the filmed mean raised by 16%: **pelvis 1.5 to 3.1, head 2.0 to 4.2, hand 1.3 to 4.9 m/s**. Able walker, own reflexes, 40 forward and 40 backward falls, each direction on its own.
- Pelvis outside, in a direction: no answer for that direction. Both outside: stop, and say so.
- Head or hand outside: nothing is claimed about that part, whatever it shows.

## Method
- **Falls**: powered leg, 40 forward and 40 backward, from new people (seed 8103) tripped or shoved. A fall is forward if the body is ahead of the feet when something other than a foot first lands.
- **Certain**: the earliest instant (50 ms grid, bisection) from which six copies of the person, five of them moving a hair differently (0.03 m/s, 0.03 rad/s), all fall on their own reflexes. It needs the future, so no leg can have it.
- **What a leg could have**: an alarm, a weighted sum of trunk lean and rate, pelvis drop, body ahead of or behind the feet, speed error; fitted on 60 other falls and 60 recoveries (seed 8102), set so that 5% of recoveries would trip it (also 20, 10, 2%). **Late**: the walker's own "I am falling" flag.
- **Knee rules** from that instant to the ground: as now; lock (bending blocked, never slips); free; give way at 25, 60 or 120 N m; straighten in the air then give way at 60 (Hanausek's order); kneel on purpose with the motor. Ankle, hips and sound leg do what they do now.
- **Measured**: downward speed of pelvis, head, prosthetic knee and hands at their first touch, what lands first, time to it. Primary: pelvis and head. A head that never lands counts as 0. Prosthesis ahead or behind, loaded or not, reported apart.
- **A rule beats the present one** in a direction if the mean paired change is at least 0.3 m/s slower at pelvis or head, its bootstrap 95% interval excludes 0, and the other is not 0.3 m/s or more faster.
- **The price of being wrong**: 60 other people who were going to recover (seed 8104), each rule switched on at their most dangerous instant, for good. Count who now falls.
- **If time allows**: 12 falls, whether the clairvoyant body of `run.mjs` can still save them from the "certain" instant.

## What I expect
| | Expected | Wrong if |
|---|---|---|
| Gate, pelvis | 2.6 m/s, passes both ways | outside the band |
| Gate, head | forward 4.5 m/s, fails; backward 4.0, passes | the reverse |
| Certain until first landing | 0.45 s; the 5% alarm 0.10 s later | under 0.25 s, or the alarm before certain in most falls |
| Forward, lock against give way | pelvis no more than 0.3 m/s apart; prosthetic knee lands first in most falls that give way, hands in most that lock | more than 0.5 apart |
| Backward | giving way at 120 N m brings the pelvis down 0.4 m/s slower than letting go; lock is worst for the head | letting go is as good |
| Prosthesis in the air or unloaded | rules differ by under 0.2 m/s | over 0.4 |
| Any rule beats the present one both ways | none | one does |
| Price: recoveries turned into falls | now 0, lock 15%, give way 120: 25%, 60: 45%, 25: 60%, free 70% | lock costs more than giving way |

**The bet in one sentence:** how the knee behaves changes the landing less than being wrong about the fall costs, so the honest rule is to keep trying to save the step until late, and then give way against strong resistance rather than lock or let go.

## Limits known beforehand
One plane, so no turning onto the side, which is how people spare head and hip. Arms with assumed strength (60 N m). No soft tissue, so speeds are given and not forces. The braced body is one recipe for everybody. The alarm sees signals above the leg, which a leg alone does not have.

## Clock
First results by 03:45 UTC, last commit by 04:30. If time runs out, sample sizes shrink by the clock, never by the result, and that is stated. Changes after this commit go into README-2.md.
