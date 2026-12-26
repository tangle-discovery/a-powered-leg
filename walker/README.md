# The walker

A person walks on the powered leg, somebody shoves or trips him, and the physics decides whether he falls. One plain JS module, the same in a browser and in node. **Nothing here has been built or measured on a leg: every number is computed.**

## Results
**He survives, but not as people do.** Two walkers were frozen, each counted once; both stand. Both are computed bodies on two sound legs, not on the powered leg. They are flat: they cannot step sideways or take hold of a rail. Nothing was built.

| | fresh practice trips | gate (36 of 40 needed) | beside it | untaught numbers of people he misses |
|---|---|---|---|---|
| first walker (history: passed by the old measure of stance only, see below) | 961 of 1,000 | 37 of 40, by force 18 | 181 of 190, by force 79 | 5 of 7 |
| second walker, **was taught where to land** | 1,000 of 1,000 | 40 of 40 | 190 of 190 | **6 of 7** |
| people on a rig like it | | | 1 fall in 190, none in 214 | |

The second walker is safer, not more like people. The seven numbers were opened only after he was frozen (`check/king.mjs`, 420 trips, bounds written first). After an early trip, his change against people's: trunk 4.8 degrees (16), hip 6.7 (34), knee 36 (42, the only one right), toes up 6 (12), ground force 3.1 N/kg (8.7). The last two concern a foot first raised and then put down (delayed lowering); he never does that.

| published rig, second walker, 2 x 420 trips each | survived | early: over | middle: over / behind | late: standing on it / propped / behind |
|---|---|---|---|---|
| block loose, as published | 813 of 814 | 300 of 300 | 84 / 152 | 30 / 5 / 149 |
| loose, contact half as stiff | 814 of 814 | 299 of 300 | 76 / 160 | 52 / 3 / 129 |
| held fast | 808 of 814 | 299 of 300 | 78 / 158 | 31 / 8 / 145 |
| people | 189 of 190; 214 of 214 | 86 of 86 | 40 / 24 | 0 / 0 / 38 |

Where he lands is no evidence, since it was taught; late landings were not taught, and one in five still ends on the block or propped against it, which nobody in the papers does. This test is full: it can no longer tell good from better. So there is a harder ladder (`check/ladder.json`, 160 events a step, 0.8 m/s): shoves of 100 to 300 N times 1.5 he loses 12 in 100, times 2 28, times 2.5 46; blocks of 20 cm 4, 25 cm 17, 30 cm 39. For people no figure was opened beyond the 7.5 cm block. No hole in the model was found (`check/loophole.mjs`, 100 trips): joint moments no larger than the first walker's, no foot through floor or block, once 45 mm deep into it. But his knee is quick: after a trip it straightens at 811 degrees a second in the middle trip at 0.8 m/s, up to 1,063. The one published curve we have (one person, King 2019, differentiated by us from the traced figure, stride of 1.05 to 1.2 s assumed) gives 620 to 710.

**Stance measured by force, since 24 December (2f1a416): by that measure the first walker does not pass.** The limits come from force plates, the guard had timed the path of the foot. The recorded trips run again (`node check/regate.mjs`), limits unchanged:

| | gate | beside it | thrown out for stance, by force / by path (of 40, of 190) |
|---|---|---|---|
| first walker | **18 of 40** | 79 of 190 | 20 / 12, 109 / 54 |
| second walker | 40 of 40 | 189 of 190 | 0 / 2, 1 / 5 |

The first walker's 37 of 40 was counted by the rule of its day, 58 to 66 % for everybody, and passes only by that. He does not fall more often; he limps: his right foot stands 63.6 % of the stride at 1.1 m/s, his left 61.3, where people have 61.3 +- 1.3. The verdicts hold at 0.2 and 0.5 N/kg too. Neither walker's toe ever rested on the floor without load for 45 ms.

**Only the second able walker counts as passed.** The first stays as history, with both numbers.

The threshold of 0.3 N per kg is our choice: neither paper gives one. The two wearers of an above-knee leg behind the powered leg's limits were timed by force plates and foot markers together, so it is not certain that theirs is a pure force figure.

Repeat: `cd walker/frozen/able2 && node gate.mjs able again`. What follows is the first walker, as it was written then.

### The powered leg: practice, no gate yet

The network heel4 (`walk_powered` in `src/nets.js`) walks on the drawn leg. **It has been frozen by nobody and has passed no gate;** seed 509, the freeze and the gate wait for the commit that carries the final weights (`named.sh`). What it does on practice seeds, wearer of 1.80 m, 60 to 100 kg, 0.8 m/s:

| | rigid socket | soft socket, 400 Nm/rad |
|---|---|---|
| trips saved, seed 504 (it was chosen on that seed) | 97 of 100, one fall, two thrown out for stance | 98, no fall, two thrown out |
| stops from a walk, `check/stop.mjs` | 100 of 100 stand | 100 of 100 |
| charged to the leg, 800 events / 800 harder ones | 0.6 / 11.0 in 100 | 0.8 / 10.3 |

- With foot, knee stop and block front as stiff or as soft as their owners allow, he saves 97 to 100 (`check/variants.mjs`).
- **If the main board dies while he stumbles with the foot in the air, most fall:** 72 of 97 at 80 kg, 79 of 100 at 100 kg; with the foot loaded 17 of 130 and 18 of 106 (`check/board_dies.log`). The brake closes by itself and the knee is stiff in the swing. With the board alive none of these fell.
- He lands with 1.05 times his weight in the middle of 100 people, 1.24 at the most (looked at with the frame 0.3 kg heavier); that did not get softer by teaching.
- **The knee motor pulls with 1,850 N along its screw at the most;** the number is the drives' (`right.pull_limit_N`), its program is not written. Without the limit the drive was pulled over the 2,789 N its small ball bearing is rated for (assumed) in 16 of 100 trips of the sound foot; with it in none. What the bearing feels is more than the program gives, because friction and the motor's own rotor pull too: 2,170 N at the worst of 400 events, the drive taken as stiff. Its springiness, which nobody has measured, can bring short peaks near 4,000 N even with the limit (first try with `analysis/leg2/drivepull.mjs`, its owner's, not settled). Where no program helps: 2,744 N with the main board dead or the leads joined, for up to 10 ms; 5,406 N with a motor that turns the wrong way (`check/pull.mjs`, `check/pull_out.mjs`, figures in `check/pull.log`). Over 2,789 N the bearing is dented and carries on; at 5,230 N the rod's eye lets go for good (`right.pull_lets_go_N`, the drives' sums). In the walk only motor and brake count towards that, 3,204 N at the most, so it never lets go there. With the rotor's jerks counted, 15 of 900 runs with the wrong-way motor pass 5,230 N, all with the knee slammed against its bent end; what happens after that is not walked.
- An hour on the level warms the frame to 51 C at 80 kg and 57 at 100 kg; at 0.8 m/s, a mild walk. The heat sums' harder hour ends at 74.

### The first walker
**The gate, run once: 37 of 40 (36 needed); beside it 181 of 190; before it, 961 of 1,000 fresh practice trips.** People on a rig like it: 1 fall in 190, and none in 214. This is a computed body with two sound legs, not the powered leg. It is flat: it cannot step sideways or take hold of a rail. Nothing was built. The candidate is kept whole in `frozen/able`; `node gate.mjs able again` there repeats the count.

**The published rig** (King 2019, Eveld 2022: steel block 7.5 cm high, 12.5 long, 16 kg, riding on the belt; 1.1 m/s), `node check/rig.mjs`, two runs of 420 practice trips together. It survives, but **not as people do**:

| block | survived | caught early: foot lands beyond / on / behind the block | middle | late |
|---|---|---|---|---|
| loose, as published | 750 of 788, 95 % | 201 / 47 / 50 | 3 / 11 / 220 | 0 / 119 / 43 |
| loose, contact half as stiff | 760 of 787, 97 % | 103 / 12 / 183 | 4 / 9 / 221 | 0 / 133 / 28 |
| held fast | 701 of 788, 89 % | 199 / 34 / 63 | 10 / 12 / 207 | 0 / 121 / 41 |
| people | 189 of 190; 214 of 214 | 86 / 0 / 0 | 40 / 0 / 24 | 0 / 0 / 38 |

- **How a landing is counted, frozen since this commit** (`src/landing.js`): by the authors' rule, the path of the foot's centre. Elevating is "the foot moving upwards and crossing over the obstacle", lowering "moving downwards", delayed lowering "upwards briefly then back downwards without crossing" ([King 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11245817/)). When a foot has "come down" they do not say; here: more than 90 N on it (their heel strike, King 2019) and slower than 0.3 m/s for 20 ms (assumed). It is the fourth way we counted, chosen after seeing results; the table above is the second, a graze counted as a landing.

| block loose, 2 x 420 trips | over | standing on it | heel behind, front propped on it | behind | people over / behind |
|---|---|---|---|---|---|
| early, 0.15 to 0.40 of the swing | 282 | 1 | 0 | 15 | 86 / 0 |
| middle, 0.40 to 0.60 | 6 | 2 | 4 | 221 | 40 / 24 |
| late, 0.60 to 0.80 | 0 | **49** | 1 | 112 | 0 / 38 |

- **Two misses: in the middle he goes over in 6 of 233 where people do in 40 of 64, and in 3 of 10 late trips he stands on the block,** which nobody in the papers does.
- The picture depends on the rule, so here is the same foot counted where it first carries a share of body weight (over / on / propped / behind). Early: at 0.1 201/47/0/50, at 0.2 239/18/0/41, at 0.4 267/16/0/15, at 0.6 271/12/0/13. Middle: 3/11/0/220, 5/11/0/218, 5/8/3/214, 20/7/3/184. Late: 0/37/82/43, 0/26/93/43, 0/1/118/43, 0/1/118/43. That he nearly never goes over in the middle holds at every rule. Whether a late foot stands on the block or is propped against it turns on the rule alone.
- Could he? A search with the outcome known in advance found a way over in 39 of 88 middle trips: 8 of 9 caught at 0.40 to 0.44 of the swing, 24 of 29 to 0.48, 6 of 13 to 0.52, 1 of 37 later. Spread evenly over 0.40 to 0.60 that is about 45 in 100 (people 62). **It is what our search found, a lower bound for this body, not a limit.** Of 21 trips caught between 0.48 and 0.56 a search with twelve starts instead of three, half of them from elsewhere, brought 4 over; two of these needed the extra starts. (It judged "over" where the foot first carried 0.4 of body weight, the third rule.) And for early trips it could bend the hip 87 degrees further than in walking and still stay up in 48 of 48. So the body is able; with effort free it still bends only 5 degrees more, because no obstacle it ever met asked for more. People do not know how high a thing is.
- Late, the weight comes on about 0.1 s after the hit, as long as his reaction takes: mechanics decide where that foot lands, not a choice.
- The tip of the shoe is often above 7.5 cm when a late trip is ordered; then only the ball or the heel meets the block. A sole rubbing on the block's front edge between those points is not in the model.
- A 16 kg steel block, wider and longer than it is high, would carry a foot. Limits of the model: the block cannot tip, neither when it is struck nor under a foot at its edge, and its friction on the belt, 0.6, is assumed.
- Early and late landing had been rewarded in training, the middle not. An earlier version of this count knew only "over" and "down" and said "lifts over in 72 % of late trips"; that was wrong, those feet stood on the block.
- 49 of 840 blocks (48 with the loose or fast block) never touched the foot; in the paper 6 of 196.
- How stiff a toe meets a block is **assumed**. No measured force of a tripping foot was found. The nearest: an exoskeleton shank of 4.2 kg with a tennis ball for a toe, 0.5 m/s, gave 200 to 280 N (https://arxiv.org/abs/1909.07205). Here the toe is several times faster and the push is about 900 N, 630 N at half the stiffness.
- Seven things nobody rewarded, against King 2019 (`node check/king.mjs`, bounds written first): 5 of 7 wrong. After an early trip his hip bends 4.6 degrees more than in walking (people 34), his knee 20 (42), his ankle 1.8 (12), and the foot comes down with 4.1 N/kg more (8.7); after delayed lowering the knee 11 more (50). The two trunk numbers lie within the bounds. (With the two earlier ways of counting: 4 of 7 wrong.)

## Use
```js
import { createWalker, fairRun } from './walker/src/index.js';
const w = createWalker({ person: { mass: 80, height: 1.8, speed: 1.0 } });   // limb: 'powered' (default) or 'able' = two sound legs
w.step(dt);                 // seconds since the last frame; it takes 1 ms steps inside
const f = w.state();        // everything to draw, see below
```
| call | does |
|---|---|
| `push(N, s, height)` | a shove at that height, forward + |
| `trip({side, at, height})` | the next swing of that foot (`'prosthetic'`, `'sound'`) meets a block at the share `at` of its swing |
| `stone(ahead, h, w)` | something on the floor, metres ahead |
| `setSpeed(v)`, `stop()`, `walk()` | asked speed, 0.6 to 1.35 m/s; stand still; go on |
| `stairs({ahead, steps, run, rise})`, `getUp()` | stairs up; get up once he lies (`does === 'lies'`) |
| `cutPower()`, `restorePower()` | the battery |
| `setLeg({mistakes: [...]})` | records of `order/mistakes-*.json`, unchanged; `[]` undoes all |
| `answers` | for each mistake `'acts'`, `'harmless'` or `'not shown by this walker'` |
| `snapshot()`, `restore(s)` | the whole state; the same state and the same calls give the same bits |
| `fairRun(w, event)` | the same event from the same instant on this leg and on two sound legs; `w` is not moved |

`fairRun` returns `verdict`: `'saved'`; `'the leg'` (he falls on this leg, the sound body does not: only this is `charged`); `'not the leg'` (both fall); `'was falling already'`; `'cannot say'`.

## One frame
`state().pose` has the names and signs of `person/README.md`, in degrees: `hip_L hip_R knee_L knee_R ankle_L ankle_R trunk pelvis_tilt head shoulder_L shoulder_R elbow_L elbow_R`, and `root` = hip centre in metres `[x, 0, z]`. **The leg is on the left** (changed 24 December, 14:38 UTC, commit d050f01; it was the right). `head` is only a share of the trunk's lean, no joint of its own.

Further: `does`, `status`, `com`, `contacts` (place and force of every touching point), `obstacles`, and `drive` (torque and limit of each motor, brake, copper and can temperature, battery power, what broke, highest force so far).

## Who knows what
- **The person** feels his whole body 70 to 120 ms late, the trunk included. That a foot struck something, how long ago, and how far the swing had come reach him after the same delay. He feels a hit on the artificial foot too, as a jolt in the socket. Undelayed: the stiffness of his own muscles, and the sight of stairs.
- **Orders to a drive stop** (the drive itself alive): the motor's leads are joined after 10 ms (left out here) and it only brakes, at the ankle about 60 Nm at the most, near 1.3 rad/s with cold copper; at the knee the brake closes too. Parameters `ankle.leads_joined`, `knee.leads_joined`. A loose or broken lead and a dead processor are not this case: there the joint is loose.
- **Mistakes** change one number of the leg each (`src/mistakes.js`). No line anywhere says "fall".

**All the leg's controller hears**, every 20 ms, 10 ms old:

| | from |
|---|---|
| tilt of the shank and how fast it turns | motion sensor in the shank |
| knee angle and speed | knee sensor, on the leg's own side of any play in the socket |
| ankle angle and speed | ankle sensor |
| weight on the leg, push along the floor | load cell |
| the four above once more, 40 ms earlier | its memory |
| its own clock through the step, its last three commands | itself |
| how long its last stance was | load cell and clock |
| time since the toe struck something | load cell and clock |
| weight and height of the wearer | set at the fitting |
| battery on or off; "I am getting up" | battery; a button |

It is not told the speed the wearer wants, where the block is, or anything about his body. Assumed: the sensors are exact, and the load cell feels a toe hit cleanly.

## How it learned
By falling, many thousand times, on people and trips made up for practice. **Partly it was taught:** a search that knows the future tried corrections on practice trips the network had lost until it found one that saves the person, with the same muscles and only after his reflex delay. The network then copied those from what the person had felt by then, nothing more, and went on practising by itself (`train/teach.py`). It was also rewarded for lifting the foot over early in the swing and putting it down late, as people do. The 40 trips of the gate and everything drawn like them were kept out of all this.

## Commands
| | |
|---|---|
| `node gate.mjs able again` | runs the counted trips afresh and compares with the kept count |
| `bash named.sh COMMIT` | all the walker owes the named commit, in order: the leg's numbers, seed 509 once, freeze, gate, stairs, fair counts, stopping, every mistake, films. It spends seeds that can be spent once: only when the commit is named |
| `train/look.sh` in a folder of `train/bundle.mjs` | the looks alone, on practice seeds, rigid and soft socket |
| `node rehearse.mjs able 200` | the same rig on people who are in no counted set |
| `node test.mjs` | about a minute |
| `node check/board_dies.mjs [30]` | the main board dies while the knee bends fast: in stumbles (practice network) and as a plain sum; last printout `check/board_dies.log` |
| `node check/machine.mjs [-v] [-w]` | everything the walker takes for the machine leg against the drawing and the owners' files; run it before any teaching; the table is MACHINE.md |
| `python check/stairs_sums.py`, then `node check/stairs_measured.mjs -w` | stairs up as measured motion through the drives, beside the heat sums; the first reads a clean copy of a commit (`AT=`) |
| `node check/heel_check.mjs FOLDER` | heights, heel and ball of the machine against the drawing and the heel owner's table, pressed by hand and in walking |
| `node train/parity.mjs` | the engine in JS and the C it is trained in give the same bits |
| `python check/mujoco_check.py` | the equations of motion against MuJoCo |
| `python check/block.py runs/X.pol` | block and recovery beside King 2019 and Eveld 2022 |
| `python train/feasible.py runs/X.pol 60` | can such trips be survived at all? A search that knows the future |
| `python train/teach.py runs/X.pol runs/lessons.bin 600 52000` | makes lessons from practice trips |
| `node mkleg.mjs` | reads the leg's numbers again from `analysis/leg2`, `v2/layout.py` and `order/` |

Training: `node train/base.mjs > build/base.txt; train/build.sh; build/ppo able runs/X.pol 60`, then `node train/export.mjs walk_able=runs/X.pol`. The rules of the count are in `gate-rules.json`, what was expected in `PREDICTION.md`.

## Beside the published trips
Same rig in both papers: 16 kg of steel, 7.5 cm high, 12.5 cm long, foam in front, riding on the belt ([King 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6558741/), [Eveld 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9502957/)). In ours:
- **the block never moves.** Theirs could be pushed along the belt; they chose the weight so that it hardly would. Ours should be the harder one.
- **it is higher than 7.5 cm in 76 of 300 practice trips** (nine in ten under 11.2 cm, highest 16.0; `node walker/check/block_height.mjs`), because the rule we took over raises it until it catches the foot.
- **force at the toe: not found in the papers** (text read, plots not measured). On a sound foot ours is a spring of 24 kN per metre at heel, ball and toe each (the machine's foot has no soft toes: 110 kN per metre for the first 8 mm, then 400, its owner's hand estimate, 60 to 400), times 1 + 1.5 x speed in m/s: at 3 m/s it is 5.5 times as stiff, so 1200 N means about 9 mm of give. Over all moments of the swing, frozen walker, same 300 trips: highest push at the block 940 N in the middle trip, over 1,480 N in one of ten; 18 Ns in the first 100 ms.
- **lifting over or putting down** was taught at both ends of the swing (see `PREDICTION.md`), so likeness there proves nothing.

## What it leaves out
It is flat. He cannot fall sideways, step aside, swing a leg round, turn or hold a rail. The foot is one stiff piece. Nothing wears. The socket's play sits at the knee's axis, but the pyramid is about 60 mm above it (`v2/layout.py`): with 2.6 degrees of play the knee is really up to 2.7 mm further forward or back than shown. The toes-up stop is an upper bound.

**The socket.** The walk is taught with a stump that sits rigidly in its socket. That is the kinder case. In real wearers the thigh bone turns in the socket: one wearer 6 degrees extended at mid-stance and 6 flexed at toe-off ([Convery and Murray](https://pubmed.ncbi.nlm.nih.gov/11860096/)); five wearers over a whole step 15.4 (scatter 6.4) and 16.0 (9.7) degrees in two kinds of socket ([Maikos 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8383143/), table 2). `leg.socket = { turn_Nm_per_rad: 300 }` makes it soft; 300 to 500 gives 9 to 16 degrees at 80 kg (`node check/socket.mjs FOLDER`). The turning is taken in line with the knee. The slide of the bone in the socket (16 to 24 mm in the same five wearers) is left out.

Every number of the machine leg, with its source or the word assumed, is in [MACHINE.md](MACHINE.md).

## Whose leg, how long, and what this can never show

- **Length.** The leg stands in a sole as thick as a work boot's: knee axis 523 mm, ankle axis 115 mm above the floor (`v2/layout.py`, FLOOR_Z -23; the boot sole of 32 mm behind it is assumed). The wearer is a person of about 1.8 m whose shins are some 2 cm shorter than the average for that height; the drawn leg fits them. (Average: knee at 0.285 of body height plus the sole, a textbook share from memory; no source could be opened, so it is assumed.) Both sides of every push are this same body: knees at 523 mm, hip at 964. Their weight may vary. **Another height is refused: "made to measure"**, because the drawn leg has one length.
- **Does the moved knee change the frozen walker?** No overall change seen, though single trips do change. The same 1,000 practice trips (seed 620, 1.80 m, 1.1 m/s, two sound legs): 962 saved with his own knee height, 963 with 523 mm. In 35 trips the outcome changed, 17 one way and 18 the other. `node walker/check/knee_height.mjs 1000 620`. The gate's own 40 trips were not run again, so that they stay counted once.
- **Knee.** Rubber from 107 degrees of bend, hard end at 112. Stiffness of both assumed (2,000 and 20,000 Nm/rad). Straight: rubber to 30 Nm at 0.97 degrees, then steel, 27,000 Nm/rad; its owner's hand sums.
- **It can never say anything about** the side step, turning, kerbs and slopes taken at an angle, falls to the side, crutches, a rail or a hand on the wall: the model is flat and has no hands that hold. **A ladder** needs hands too: nothing. **Walking backwards** would be possible in a flat model, but nobody taught it: nothing. **Getting up from the floor** is here only as a flat movement without turning onto the side or pulling up on a chair, which is how many wearers do it: no evidence for them. What it can speak of: walking ahead on the level, coming to a stop, trips and shoves from the front or behind. On stairs only the drives' strength, not the balance.

## Whose fault is a fall

Every event happens twice from the same state: on this leg, and on two sound legs of the same body. **A fall is charged to the leg only where the sound body stays up. Where it falls too, the answer is "not the leg"; where one of the bodies would not have walked on even undisturbed, it is "cannot say".** Rules: `fair-rules.json` and, with harder events, `fair-rules-hard.json`, both written before any result.

On a ladder of pushes (0.2 s, 1.1 m up, 80 kg, ten moments of the stride each; `node walker/check/fair_pushes.mjs`):

| push | saved on this leg | the leg's fault | not the leg's fault |
|---|---|---|---|
| 200 N, either side | 20 | 0 | 0 |
| 300 N from the front / from behind | 9 / 10 | 1 / 0 | 0 / 0 |
| 400 N | 7 / 10 | 1 / 0 | 2 / 0 |
| 500 N | 5 / 9 | 1 / 1 | 4 / 0 |
| 600 N | 3 / 6 | 0 / 2 | 7 / 2 |
| 700 N from behind | 2 | 4 | 4 |

On practice trips and pushes, 60 to 100 kg, seeds 801 to 804, 800 events each (`node walker/fair.mjs 200 801`, `HARD=1` for the harder ones), in every 100:

| | both saved | charged to the leg | both fall | only this leg saved him |
|---|---|---|---|---|
| events of the first rule, rigid socket | 98.4 | **0.6** | 0.1 | 0.9 |
| the same, soft socket | 97.9 | **0.8** | 0.3 | 1.1 |
| harder events, rigid socket | 69.8 | **11.0** | 7.3 | 12.0 |
| the same, soft socket | 69.8 | **10.3** | 7.4 | 12.6 |

The last column is as large as the one charged. So these events do not tell this leg from two sound ones **in this computed body**, and that is no proof that the leg is as good as a sound one: the sound body has a network of its own, which takes over in mid stride from a gait that is not its own. The number that counts comes once, on the frozen walker, 1,000 events by each rule; there is none yet.

## The mistakes, walked

`mistakes.json`, made by `check/mistakes_table.mjs` on the farm (`train/look.sh`), **practice: the network has passed no gate.** 103 records of `order/mistakes-*.json` and two of `making/` go into the leg as they stand; one man walks with each at 80 and 100 kg: on the level, shoved from behind and from the front, tripped at either foot, and an hour. A scene counts only if the right leg passes it.

- **22 end in a fall**, and all 22 turn round when the mistake is undone. `watchdog_silent` and `orders_stop_leads_joined` fall in most shoves and trips; `cell_wires_swapped` even on the level, after 5 to 8 s; `magnet_18deg`, the knee motor turning the wrong way, on the level too, after 5.3 s, and in every shove and trip; `brake_shim_three` and `plug_not_seated` when tripped or shoved; the ankle that gives no push (`ankle_phases_swapped`, `ankle_key_missing`, its angle sensor's leads swapped) in a shove from behind. **Twelve fall in one scene only.** Nine of them in a shove of 200 N from behind at 80 kg: those whose knee motor gives nothing or too little, `nut_missing`, `crank_pin_clips_missing`. Three when the sound foot meets a block late in its swing, at 100 kg: those whose ankle screw is held no more when it is pressed, `ankle_keeper_missing`, `ankle_bearing_reversed`, `ankle_nut_ring_missing`; there he stayed up before the knee motor's pull was limited. The cause was not found. That is thin evidence: the 20 repeats differ by 1 to 20 g of weight only, and a slightly different shove may spare them.
- **25 are felt:** he stays up, with other steps, more work for hip and sound leg, or less push.
- **22 are harmless here:** no bit of the walk differs. That means the sum has no number for them, not that the part may be left out; wear, noise and the second mistake are not in it.
- **36 are not shown:** heat inside a board, charging, latches, dust, bearings that wear. The table gives the reason with each.
- Play in a joint (`eye_nut_loose`, `test_loose_foot`) first seemed to throw him at once. That was a break in our sum, not a fall; it is mended, and `check/whole.mjs` looks at every record for it.

## Coming to a stop

Not taught. He slows to 0.6 m/s, sets the machine's foot in front and holds one posture of seven fixed angles, feet 49 cm apart, 47 % of his weight on the leg. Told at any moment of the stride, 60 to 100 kg: 100 of 100 stand, at the latest 4.5 s after the word, with the rigid socket and with soft ones of 300 to 500 Nm per radian (`node walker/check/stop.mjs FOLDER`; found by `check/stop_tune.mjs` on other people). From there he does not walk on, and nobody has pushed him while he stands.

## Stairs up: measured motion, no walk

No network climbs stairs here. `node walker/check/stairs_measured.mjs` moves knee and ankle as people were measured on stairs and lets the walker's own drives, copper, frame and battery give what they can, 0.5 m/s of tread, battery at 10 %, room 30 C, trousers. **It says nothing about balance.** Beside it stand the heat sums (`analysis/leg2/full.py`, run by `walker/check/stairs_sums.py`); all of it is computed, nothing was built.

What is left of the push people use, at its peak, one minute up:

| | knee: walker (sums) | ankle: walker (sums) |
|---|---|---|
| evening, straight after an hour's hard walk, 60 kg | 100 % (100) | 100 (99) |
| 70 kg | 83 (100) | 99 (96) |
| 80 kg | 40 (47) | 73 (71) |
| 90 kg | 24 (31) | 59 (58) |
| 100 kg | 19 (25) | 51 (50) |
| rested, 80 kg | 95 (100) | 100 (99) |
| rested, 100 kg | 74 (79) | 100 (99) |

- 40 cases, both joints: half agree within 1 Nm. Worst: the walker's knee gives 14 Nm less than the sums' at 70 kg, 13 less at 60 kg, because its copper runs 2 to 5 K warmer there and meets its limit sooner. With temperature and cut taken over from the sums, so that only the two sets of drives are compared, the worst miss is 7 Nm.
- **The heat of the motor boards is not in the walking figure.** On evening stairs those boards cut first from 80 kg up; the walker has no such temperature, so that limit is taken over from the sums and is no agreement of two computations.
- The sums' cooling air is still provisional (`walker/stairs.json`, `air`).

## Which figure from which commit

`node walker/mkleg.mjs` reads committed files only and writes this table itself. A powered result is worth something only for the leg in this table.

<!-- leg data: written by mkleg.mjs -->
| file | last commit | what the walker takes from it |
|---|---|---|
| `analysis/leg2/mass.json` | 7773a15 | weights, centres and inertias of shin, foot, socket part |
| `analysis/leg2/drive.json` | 7773a15 | motor torque and speed with the voltage, losses, heat, brake slip |
| `order/mistakes-drives.json` | d8a6ff0 | what the knee drive bears in push and pull, where it lets go for good, and how hard its program may pull |
| `analysis/leg2/states.json` | f1765cc | the six states, written in src/core.js by hand after it |
| `v2/layout.py` | ff9134f | axes, cranks, screw leads, floor |
| `v2/knee.py` | ab25890 | hard end of the knee |
| `analysis/leg2/helper-spring.json` | 0d7d054 | the ankle's spring and stop |
| `analysis/leg2/braketest.json` | cc63c22 | closing time of the brake, computed and doubled by the drives' owner |
| `analysis/leg2/heat.py` | 1878012 | the coil that holds the brake open, and where the rubbing heats |
| `analysis/leg2/drivejoints.py` | d8a6ff0 | the screw efficiency with which the brake was counted |
| `analysis/leg2/drivejoints.json` | d8a6ff0 | the drives' own stiffness |
| `analysis/leg2/heel_curve.json` | 770f68c | force against travel at the ground under heel and ball |
| `v2/mesh/foot.npz` | bc80246 | how high the drawn sole is over the floor at heel, ball and toe tip, foot flat |
<!-- end of leg data -->

- The masses are the sums' run on the solids of 6a0df59: shin with both drives 4.42 kg (4.04 before). No powered walker is frozen yet; the one to be frozen is taught and counted on this leg.
- The brake's closing time: 50 ms in every count, from `analysis/leg2/braketest.json` (12 to 24 ms computed, doubled; nothing measured). The 75 of the older sums has no source. The teaching covers 20 to 100.
- Top speed of the motors: 557 rad/s at 30 % charge, without field weakening, which nobody has shown on this motor. The knee then turns at most 377 to 600 degrees a second without load, by its angle. That is without load: the battery's voltage sinks with the power drawn (35.2 V and 0.312 ohm at 30 % charge, cells aged by half, assumed), and the top speed with it.

## Second able walker against measured people, level walking, worst first

`node walker/check/gait_check.mjs`, ten strides, one person of 80 kg and 1.80 m on two sound legs. The size of a miss is given in units of the spread between people; above 2 it is outside most of them.

| speed | what | miss, times the spread | highest value, walker / people |
|---|---|---|---|
| 0.8 | force on the floor | 2.9 | 11.9 / 10.2 N per kg |
| 0.8 | ankle power | 2.4 | 1.7 / 2.2 W per kg |
| 0.8 | ankle angle | 2.0 | |
| 1.25 | ankle power | 1.9 | 1.9 / 3.7 W per kg |
| 1.25 | force on the floor | 1.9 | 12.4 / 10.9 N per kg |
| 1.25 | ankle angle | 1.7 | |

Knee and ankle moments and the knee's angle lie at 1.2 or less; the knee's power at 1.3 and 1.4. So he comes down harder than people and pushes off too weakly with the foot, at 1.25 m/s with half their power. Stairs were never taught, so the walk has none; what the drives give there is in the next part.

## Does the brake hold when the battery is gone? No walker needed

`python walker/check/brake_holds.py`, written to `brake-holds.json`. A wearer of 100 kg; computed, nothing built. Asked: the moment that straightens the knee in sound adults (mean + 2 SD, Lencioni 2019), and the stumble of the drives' owner (2.1 Nm per kg at 32 degrees, assumed). Held: a new brake through the screw's lever at that angle; the lining's friction is assumed.

| | the knee must hold | brake whole | one nest of springs missing | no brake |
|---|---|---|---|---|
| level walking | 74 Nm | 256 | 213 | 0 |
| stairs up | 163 Nm | 311 | 260 | 0 |
| stairs down | 164 Nm | 312 | 260 | 0 |
| a stumble | 210 Nm | 286, up to 136 kg | 238, up to 113 kg | 0 |
