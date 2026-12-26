"""python making/why/record.py KEYS   writes making/why/mistakes.json and first.json: what was found for the mistakes and for the sentences a visitor reads first (list and reasons: the tester's notes). KEYS comes from: python making/why.py --keys KEYS. What is not named here is cut."""
import json,hashlib,os,sys
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; K=json.load(open(sys.argv[1])); sign=lambda t:hashlib.sha1(" ".join(t.split()).encode()).hexdigest()[:10]
D="python making/why/drive.py "; F="python making/why/phases.py "; W="node making/why/walk.mjs "; O="python making/why/outside.py "
T="drawing: "
P={
"nut_missing":(D+"nut_missing","screw pulled forward: with the nut stops after .01 mm, without it free for 8; sleeve pushed back: 0 mm against the nut's washer, without them free for 5, so nothing presses it, and it is the only thing between hub and screw (gap .94). The brake's hub is held on the screw by its own key: blocked after 1 degree, without that key free"),
"taper_missing":(D+"taper_missing","with the sleeve hub and screw are joined without a gap; without it .94 mm all round, free to turn, and no other piece touches both. The brake's hub stays blocked on the screw after 1 degree by its own key"),
"cross_pin_missing":(D+"cross_pin_missing; "+W+"--pull","eye pulled out: with the pin 0 mm, without it free for 15; pressed in it stops after .05 either way. In the first swing of the computed walk the drive pulls with 480 N at 80 kg, 380 at 100"),
"springs_three":(D+"springs_three","six nests of one kind press the brake, nothing else does; three left: .50 of the force, and torque goes with force"),
"balls_three":(D+"balls_three","own Hertz sum: 18 balls take 7,135 N, 16 take 6,342, 11 % less; the largest push in our walks is 5,788 N, where the brake slips"),
"phases_swapped":(F+"phases_swapped","leads right: 1.0 of the torque all round; two changed over: mean 0, swinging from -1 to +1, 40 changes of sign a turn, so it is held at some places and thrown at others"),
"loom_phases_swapped":(F+"phases_swapped","the motor's three leads changed over anywhere between board and winding: mean torque 0 instead of 1.0, swinging from -1 to +1, 40 changes of sign a turn"),
"ankle_phases_swapped":(F+"phases_swapped","same windings and magnets as the knee's (18 coils, 20 magnets in v2/out/adrive.json): mean torque 0 instead of 1.0, swinging from -1 to +1"),
"star_end_swapped":(F+"star_end_swapped","right: 1.0 all round. One end turned: mean .333, from -.333 to 1.0, 20 lows a turn; voltages between the leads when turned by hand 1.73 1.73 1.73, with the mistake 1.73 1.00 1.00"),
"ankle_stop_ring_missing":(D+"ankle_stop_ring_missing","tube driven back, toes down: with the ring it stops on rubber after 16.2 mm (20 degrees), without it on the housing's metal lip after 16.5; nearer than that nothing touches either way"),
}
first={
"step/foot.073":("python making/why/steps.py foot foot.073",None),
"kind/foot/heel_bar/without":(O+"heel_bar","sole's heel turned down 1 degree about the toe: with the bar it bites the blade with 2,105 mm3, without it with 36, and those are the soft hook at the toe"),
"kind/socket/cuff/does":(O+"cuff","level lines from every set screw, the clamp's bolt and the load cell, 72 each: with the cuff all 72 end on it, without it none"),
"kind/foot/outsole/without":None,"kind/socket/frame/without":None,"kind/covers/shell_fu/without":None,"kind/covers/shell_fl/without":None,"kind/covers/guard_left/without":None,"kind/covers/shell_ca/without":None,
}
def put(k,v): 
    w=K[k]['words']; return {"words":sign(w),"how":"cut"} if not v else {"words":sign(w),"how":"taken out","by":v[0],"saw":v[1],"written":"after"}
M={k:put(k,P.get(k[8:])) for k in K if k.startswith('mistake/')}; assert all('mistake/'+x in K for x in P)
json.dump(M,open(R+'making/why/mistakes.json','w'),indent=1,ensure_ascii=False)
r=json.load(open(R+'making/why/first.json'))
Fi={k:put(k,v) for k,v in first.items() if k!='step/foot.073'}
Fi["step/foot.073"]=put("step/foot.073",(O+"heel_bar","after the sole only the bar and its 2 screws are put on; with the bar the sole's heel is locked at 1 degree (2,105 mm3), without it free but for the soft hook at the toe (36)"))
X={
"readme/spring_helps":("the spring that helps it",(W+"--warm helper_spring_missing 15","ankle's copper after 15 minutes on the level: with the spring 53 C at 80 kg and 63 at 100, without it 68 and 99 (computed walker, passed no gate)")),
"readme/not_a_heavy_man":("After an hour's walk the knee's motor is too hot to climb long.",None),
"readme/battery_lasts_shorter":("If our knee takes as much, its battery lasts shorter and it carries less.",None),
"readme/blade_no_safety":("Where the upper blade leaves its clamp the stress still grows with every finer mesh, so no safety is claimed there.",("analysis/leg2/foot.json, fe: coarse, fine, finest (made by analysis/leg2/foot.py)","largest stress along the blade 353, 461, 562 MPa on three meshes, each finer: +31 %, +22 %, not settling; making/limits.json names the place and gives no safety figure")),
"readme/dead_battery":("With a dead battery the brake holds the knee and nothing lifts the toes.",(W+"brake_key_missing; "+W+"--toes","battery cut at ten moments, 80 and 100 kg: with the brake up to 293 Nm at the knee and none of 20 folds, without it 0 Nm and 1 of 20 folds. Toes in mid swing: lifted 6 to 7 degrees with the battery, 0 to 1 the other way without")),
"readme/hand_release":("A hand release lets him sit.",None),
"readme/cell_fire":("One burning cell will probably light the others.",None),
"page/he_falls_judged":("On two sound legs he takes the same shove and stays up.",(W+"--fair","66 shoves at 80 and 100 kg reckoned beside the page's own judge: it said 'the leg' 7 times, and all 7 times he stayed up on two sound legs; of the 16 falls it did not charge to the leg, 14 are falls on sound legs too, in 2 he stays up on them but does not find his pace again")),
"page/held_by":("6 pieces are in the way.",None)}
for k,(w,v) in X.items(): Fi[k]={"text":w,"words":sign(w),"how":"cut"} if not v else {"text":w,"words":sign(w),"how":"taken out","by":v[0],"saw":v[1],"written":"after"}
json.dump(Fi,open(R+'making/why/first.json','w'),indent=1,ensure_ascii=False)
import collections; print('mistakes',collections.Counter(v['how'] for v in M.values()),'first',collections.Counter(v['how'] for v in Fi.values()))
