"""How many watts per kelvin more must leave the leg so that a walker keeps every limit for an unbroken hour, and from where: frame, motor cans, both, or both and the inside air.
python needs.py            needs.json, a minute
python needs.py --check    the stored file
80 kg and 100 kg, long trousers, 1.25 m/s, guards on the frame, stages on the shin field with 0.8 W/K of blown air (3 l/s). The kelvin is counted to the ROOM air; air already warmed counts less. On top of what goes without a blower. Limits: winding 120, shells 53 C, boards by the maker's rule. The guard's own warmth is not judged here: it needs moving air behind all of it. Computed, nothing built."""
import sys,json
import numpy as np
import leg,drive as D,heat as H,evening as V,winback as W
from leg import HERE
WAYS={"frame, any face":(("frame",1.),),"cans, half each":(("knee_housing",.5),("ankle_housing",.5)),"ankle can alone":(("ankle_housing",1.),),"half cans, half frame":(("knee_housing",.25),("ankle_housing",.25),("frame",.5)),"inside air":(("inside_air",1.),),"a third each: cans, frame, inside air":(("knee_housing",1/6),("ankle_housing",1/6),("frame",1/3),("inside_air",1/3))}
def at(kg,room,push,way,g):
    c=V.CASES["level_1.25"]; c=D.soft(c) if push==D.PUSH[1] else c; o=W.opt(dict(field=True,blow=0,loss=1.45))
    with W.at(o,room,True): H.WHATIF.update({("stage","room"):(1,.8),**{(n,"room"):(1,g*f) for n,f in WAYS[way]}}); T=H.walk(c,kg,60,dt=30.)[0]; z=D.run(c,kg,60,90.,90.,V.STAR); return T,dict(winding=max(T[0],T[2])-H.LIM,shells=max(T[8],T[9])-H.MAY["covers"],board=max(W.reads(o,j,D.mean(z[j]["Pst"]),T)-H.board_C_for(float(np.abs(z[j]["I"]).max())) for j in("knee","ankle")))
def need(kg,room,push,way,only=None):
    f=lambda g:max(v for k,v in at(kg,room,push,way,g)[1].items() if only is None or k==only)
    if f(0.)<=0: return 0.
    if f(20.)>0: return None
    a,b=0.,20.
    for _ in range(9): m=(a+b)/2; a,b=(a,m) if f(m)<=0 else (m,b)
    return round(b,2)
def main():
    H.shape(); o=dict(made_from=leg.fingerprint(),kind="computed",needs_W_K={}); 
    for kg in(80,100):
        for room in(20,30):
            for p in D.PUSH: o["needs_W_K"][f"{kg} kg, room {room}, {p} Nm/kg"]={w:dict(all_limits=need(kg,room,p,w),winding_only=need(kg,room,p,w,"winding"),shells_only=need(kg,room,p,w,"shells")) for w in WAYS}
    return o
def check():
    F=json.load(open(HERE+"/needs.json")); a=need(80,30,1.2,"frame, any face"); b=F["needs_W_K"]["80 kg, room 30, 1.2 Nm/kg"]["frame, any face"]["all_limits"]; r=[(F["made_from"]==leg.fingerprint(),"needs.json is from the solids as they are now"),(a==b,f"80 kg, 30 C, 1.2: {a} W/K as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/needs.json","w"),indent=1); [print(k,*[f"\n    {w:40s} {v}" for w,v in x.items()]) for k,x in o["needs_W_K"].items()]
