"""python analysis/leg2/weaken.py     the star motors with a current against the magnets (field weakening): what it gives in fast walking and on stairs, what heat it adds, and what the motor does to the board when the board stops at that speed. Half a minute. Writes weaken.json.
drive.py already uses this current without a word: its solver takes as much of it as the voltage needs, so star.json's figures have it in. Here the same solver runs with it switched off, held to a few amperes, and free.
Maker's word opened: github.com/mjbots/moteus docs/guides/field-weakening.md and fw/bldc_servo_control.h, fw/bldc_servo_structs.h: the n1 can do it, it is OFF by default (servo.fw.enable), at most half of max_current_A by default, it needs its own calibration.
ASSUMED: windings 90 C, magnets as in motor.py, the battery of drive.py. An open board is a bridge of diodes."""
import sys,os,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import numpy as np, motor as M
PI=np.pi; src=open(H+"/drive.py").read(); a="d=(b-math.sqrt(D))/A_"; assert src.count(a)==1
def solver(lim):
    s=src.replace("cache=True","cache=False").replace(a,a+f"\n        if d>{lim}: return np.inf,Tm,iq,0.,0.,0.,2"); g={"__name__":"drive_%s"%lim,"__file__":H+"/drive.py"}; exec(compile(s,"drive_with_limit","exec"),g); return g
W="star-parallel"; m=M.motor(W); m2=M.motor("delta-parallel"); psi=m["psi"]*(1-M.MAG*70); LINE=np.sqrt(3)*psi*m["p"]*PI/30; COLD=np.sqrt(3)*m["psi"]*m["p"]*PI/30
if __name__=="__main__":
    S={k:solver(v) for k,v in(("none",0.),("5 A",5.),("10 A",10.),("free",1e9))}; o=dict(characteristic_current_A=round(psi/m["L"],1),strides=[]); C=S["free"]["cases"]()
    for n in("level_1.25","level_1.6","stair_up"):
        for kg in(80,100):
            for ch in(60,10):
                for j in("knee","ankle"):
                    r=dict(case=n,kg=kg,charge=ch,joint=j)
                    for k,g in S.items():
                        z=g["run"](C[n],kg,ch,90.,90.,W); q=g["gap"](z,j); x=z[j]; i=np.abs(x["wm"]).argmax(); iq=M.i_of_T(m,x["Tm"]/(1-M.MAG*70)) ; d=np.sqrt(np.maximum(x["I"]**2-iq**2,0)); d[d<1.]=0
                        r["asks_Nm"]=round(abs(q["asks_Nm"]),1); r[k]=dict(at_worst_gives_Nm=round(abs(q["gives_Nm"]),1),asked_there_Nm=round(abs(q["asks_Nm"]),1),why=q["why"],short_ms=round(q["short_ms"]),copper_W=round(g["mean"](x["Pcu"]),2),stage_W=round(g["mean"](x["Pst"]),2),most_against_magnets_A=round(float(d.max()),1))
                    r["top_motor_rpm"]=round(float(np.abs(x["wm"]).max()*30/PI)); r["bus_V_least"]=round(float(z["V"].min()),1); o["strides"].append(r)
    B={c:S["free"]["pack"](c)["V0"] for c in(100,60,10)}; full=B[100]
    o["board_stops"]=dict(line_peak_V_per_1000_rpm=dict(cold=round(1e3*COLD,2),magnets_90C=round(1e3*LINE,2)),rpm_where_it_reaches_54V=dict(cold=round(54/COLD),magnets_90C=round(54/LINE)),battery_open_V={str(k):round(v,1) for k,v in B.items()},rpm_above_which_it_pushes_current_into_the_battery={str(k):round((v+1.4)/COLD) for k,v in B.items()},rotor_energy_J={str(r):round(.5*1.02e-5*(r*PI/30)**2,1) for r in(3000,6000,8000)})
    json.dump(o,open(H+"/weaken.json","w"),indent=1); print("characteristic current",o["characteristic_current_A"],"A")
    for r in o["strides"]: print(r["case"],r["kg"],"kg",r["charge"],"%",r["joint"],"rpm",r["top_motor_rpm"],"V",r["bus_V_least"]," | ".join(f"{k}: {r[k]['at_worst_gives_Nm']}/{r[k]['asked_there_Nm']} {r[k]['why']} {r[k]['short_ms']}ms cu {r[k]['copper_W']} st {r[k]['stage_W']} id {r[k]['most_against_magnets_A']}" for k in S))
    print(json.dumps(o["board_stops"]))
