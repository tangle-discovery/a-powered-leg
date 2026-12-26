"""Whom the leg carries: maps over weight, speed, room, clothes and battery, with the blower, with it dead, and without one.
python map.py            map.json (meant for the farm: FARM_CPUS sets the processes)
python map.py --check    one square again
Leg and limits as in carries.py: stages on the finned plate inside the shin, in the stream, with losses times 1.45, guard, blower. Walking: the heaviest kg that goes an hour with every limit kept, a hand allowed up to a minute. Stairs: after an hour on the level, moment of the knee against what a body asks. The band from the assumed numbers is in carries.json. Computed, nothing built."""
import sys,json,os
import multiprocessing as mp,numpy as np
import leg,drive as D,heat as H,evening as V,winback as W,carries as B
from leg import HERE
SPEED={"0.8":("level_0.8",.8),"1.25":("level_1.25",1.25),"1.6":("level_1.6",1.6)}; WAYS=(B.BEST,"blower dead")
def square(kg,speed,n,room,cloth,push):
    cn,v=SPEED[speed]; c=V.CASES[cn]; c=D.soft(c) if push==D.PUSH[1] else c; o=B.opt(B.ARR[n])
    with W.at(o,room,cloth): T=H.walk(c,kg,60,v=v,dt=30.)[0]; return B.over(T,o,c,kg,v)[0]
def one(a):
    kind,key=a
    if kind=="walk": return kind,key,B.heaviest([(k,square(k,*key)) for k in B.KG])
    kg,ch,room,cl,n=key; v=W.climb(B.opt(B.ARR[n]),kg,ch,room,cl,(.25,1.,3.)); return kind,key,{t:{k:v[t][k] for k in("knee_Nm","asked","bites","ankle_Nm","ankle_asked")} for t in("0.25 min","1 min","3 min")}
nm=lambda s,n,r,c,p:f"{s} m/s, {n}, room {r}, {'trousers' if c else 'shorts'}, {p} Nm/kg"
def main():
    H.shape(); J=[("stairs",(k,ch,r,True,n)) for k in(60,70,80,90,100,110) for ch in(100,30,10) for r in(20,30) for n in(B.BEST,"blower dead")]+[("walk",(s,n,r,c,p)) for s in SPEED for n in WAYS for r in(20,30) for c in(False,True) for p in D.PUSH]; o=dict(made_from=leg.fingerprint(),kind="computed",walks_an_hour={},stairs_after_the_hour={})
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",3))) as p:
        for kind,k,v in p.imap_unordered(one,J,chunksize=1): o["walks_an_hour" if kind=="walk" else "stairs_after_the_hour"][nm(*k) if kind=="walk" else f"{k[0]} kg, {k[1]} % charge, room {k[2]}, trousers, {k[4]}"]=v
    for n in("walks_an_hour","stairs_after_the_hour"): o[n]=dict(sorted(o[n].items()))
    return o
def check():
    F=json.load(open(HERE+"/map.json")); bad=[]; k=("1.25",B.BEST,30,True,1.2); a=one(("walk",k))[2]; b=F["walks_an_hour"][nm(*k)]
    for ok,x in((F["made_from"]==leg.fingerprint(),"map.json is from the solids as they are now"),(a["kg"]==b["kg"],f"one square: {a['kg']} kg as stored")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/map.json","w"),indent=1,default=float); [print(k,"|",v["kg"],v["bites"]) for k,v in o["walks_an_hour"].items()]
