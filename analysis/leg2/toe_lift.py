"""python analysis/leg2/toe_lift.py     may the motor lift the toes against the helper spring in swing? Heat and current for today's spring (from 0 degrees) and the same discs from -2 (a possible change, not drawn). 80 kg, level 1.25 m/s, stairs up; heat sum of lessheat.py. Writes toe_lift.json. Computed, nothing built."""
import sys,json,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,lessheat as H
S={"start 0 (drawn)":[[0.,5.,9.5,13.,20.],[23.2,37.1,49.1,58.,73.8]],"start -2 (not drawn)":[[-2.,5.,9.5,13.,20.],[22.7,42.,54.,63.,79.]]}
def lift(c,top):
    q=np.arange(101.); w=np.clip((q-66)/8,0,1)*np.clip((98-q)/4,0,1); a=np.asarray(c["ankle"],float); return dict(c,ankle=a*(1-w)+w*np.maximum(a,top))
o=dict(state=__doc__.split("Writes")[0].split("     ")[1],toe_tip_mm_per_degree=3.0,level={},stairs_up={})
for n,c in H.WALK.items():
    for top in(None,0.,2.,5.):
        for s,x in S.items():
            z=H.watts(c if top is None else lift(c,top),dict(parallel_curve=x)); o["level"].setdefault(n+" Nm/kg",[]).append(dict(spring=s,highest_ankle_deg_in_swing=-1.1 if top is None else top,ankle_heat_W=round(z["heat"],1),of_it_swing_W=H.phases(z)["swing"]["all_W"],most_A_in_swing=round(float(np.abs(z["I"][66:98]).max()),1),missing_Nm=round(z["short"],1)))
for s,x in S.items(): z=H.watts(H.C["stair_up"],dict(parallel_curve=x)); o["stairs_up"][s]=dict(ankle_heat_W=round(z["heat"],1),of_it_swing_W=H.phases(z)["swing"]["all_W"])
o["motor_off"]=dict(case="battery empty or board failed: nothing lifts the toes and the wearer has to walk home",highest_the_foot_can_swing_free_deg={"start 0 (drawn)":0,"start -2 (not drawn)":-2},toe_tip_lower_mm=round(174*np.sin(np.radians(2)),1),note="this is the best the foot can do without touching the spring; unpowered the toes may hang lower than that with either spring, down to the stop at -20, by weight against the drive's friction, not computed here. So start at 0 is the better one here, and a dead leg must be swung from the hip in both cases")
json.dump(o,open(H.HERE+"/toe_lift.json","w"),indent=1); print(json.dumps(o["motor_off"]))
