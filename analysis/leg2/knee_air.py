"""What the moving air over the knee motor's can is worth: minutes until the knee's copper reaches its limit, with that air and without it (the plate's air led to the fans in a duct of its own).
python knee_air.py            knee_air.json, a minute
python knee_air.py --check    one row again
80 kg, middle case, trousers, room 30 C, fans at full, from an hour of standing with the fans on; stairs also from an hour's walk. The knee's trunnions as redrawn since: sleeve d 13.0, thrust disc 336 mm2 a side. No other limit stops the walk here: which one comes first is told beside. Without the air the can keeps its trunnions, still air and rays. Second row without: the frames' inner faces lose the stream too. Computed, nothing built."""
import sys,json
import numpy as np
import leg,drive as D,evening as V,heat as H,winback as W,carries as B,minutes as Q
from leg import HERE
AIR={"air over the knee's can, as in the full run":{},"none over the knee's can":dict(knee_air=0.),"none over the can nor the frames' inner faces":dict(knee_air=0.,inner_h=0.)}
def new_trunnions():
    """0.3 mm disc of 336 mm2, sleeve d 13: the drives' owner"""
    s=H.shape(); V_=leg.verts("kdrive","trunnion_sleeve")[0]; ln=float(np.ptp(V_[:,1]))/1000; d=.013; s["R_trunnions_knee"]=(.5*ln/H.K["steel"]/(np.pi/4*d*d)+H.GAP["grease"]/H.K["grease"]/(np.pi*d*ln*.7))/2; old=H.disc_size; H.disc_size=lambda j:(336e-6,.0246,.0003) if j=="knee" else old(j)
def run(case,kg,T,o,v,most=480.,dt=30.):
    """each limit's minute, nothing cut back"""
    C=np.array([H.shape()["C"][n] for n in H.NODE]); z=D.run(case,kg,60,90.,90.,V.STAR); lim={j:H.board_C_for(float(np.abs(z[j]["I"]).max())) for j in("knee","ankle")}; P={j:D.mean(z[j]["Pst"]) for j in lim}; o_={}; T=np.array(T,float); dt=5. if v<1 else dt
    for k in range(int(most*60/dt)+1):
        if k%4==0: A,b=H.matrix(H.ours(T,v)); q=H.quick(case,kg,T); S=np.linalg.inv(np.diag(C/dt)+A); face=H.ours.guard_C
        for n,ok in(("knee copper 120 C",T[0]>=H.LIM),("knee copper starts to fade",T[0]>=H.FADE[0]),("ankle copper 120 C",T[2]>=H.LIM),("a drive board",max(W.reads(o,j,P[j],T)-lim[j] for j in P)>=0),("guard 60 C",face>=60.),("cell 60 C",H.near_cell(T)>=H.PACK_MAY)):
            if ok: o_.setdefault(n,round(k*dt/60,1))
        if max(T[0],T[2])>250: break
        T=S@(C/dt*T+b+q)
    return dict(minutes={n:o_.get(n) for n in("knee copper starts to fade","knee copper 120 C","ankle copper 120 C","a drive board","guard 60 C","cell 60 C")},at_the_end_C=dict(knee_copper=round(float(T[0])),knee_can=round(float(T[1])),ankle_copper=round(float(T[2])),frame=round(float(T[4]))),knee_can_to_moving_air_W=round(float(H.ours.src and H.ours.blown["knee_can_W"] or 0.),1))
def main(only=None):
    H.shape(); new_trunnions(); o=dict(made_from=leg.fingerprint(),kind="computed",limit_C=H.LIM,fade_from_C=H.FADE[0],rows={}); flat=Q.case(1.2)
    for n,sh in AIR.items():
        w=B.opt(dict(B.ARR[B.BEST],shape=dict(B.ARR[B.BEST]["shape"],**sh)))
        with B.moved(B.MID),W.at(w,30,True):
            if "inner_h" in sh: H.FLOW["inner_h"]=0.
            T,_=H.stand(np.full(H.NL,30.),60); o["rows"][n+" | level, 1.2 Nm/kg"]=run(flat,80,T,w,1.25)
            if only: return o
            o["rows"][n+" | stairs up without end"]=run(V.CASES["stair_up"],80,T,w,.5,60.); Tw=H.walk(flat,80,60,T0=T,dt=30.)[0]; o["rows"][n+" | stairs up after an hour's walk"]=run(V.CASES["stair_up"],80,Tw,w,.5,60.)
    return o
def check():
    F=json.load(open(HERE+"/knee_air.json")); a=main(1)["rows"]; k=next(iter(a)); r=[(F["made_from"]==leg.fingerprint(),"knee_air.json is from the solids as they are now"),(a[k]==F["rows"][k],f"{k}: as stored")]; [print("ok  " if x else "FAIL",y) for x,y in r]; return [y for x,y in r if not x]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/knee_air.json","w"),indent=1,default=float); [print(k,v) for k,v in o["rows"].items()]
