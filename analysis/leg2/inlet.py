"""If the trousers hold the warm air back: heaviest wearer for an hour, and minutes at 80 kg, with the air at the leg's inlet held at 35, 40 and 45 C in a room of 30.
python inlet.py            inlet.json (FARM_CPUS sets the processes)
python inlet.py --check    the middle case again
How much of its own warm air the leg draws in again is not settled (flow helper, analysis/air): so the inlet is given here and not reckoned. In carries.py it is drawn between 33 and 40 C round an assumed 35; here it stands still at each value and every other assumed number is drawn as there: 160 draws, long trousers, fans at full. Computed, nothing built."""
import sys,json,os
import multiprocessing as mp,numpy as np
import leg,drive as D,heat as H,carries as B,minutes as Q
from leg import HERE
INLET=(35,40,45); N=160; at=lambda x,C:dict(x,inlet_x=(C-30)/B.ARR[B.BEST]["shape"]["inlet_cloth_K"])          # the shape's 5 K over the room times inlet_x
def one(a):
    assert not any(H.EXTRA.values()); what,C,p,x=a; x=at(x,C)
    if what=="kg": return B.one(("draw",(0,B.BEST,30,True,p),x))[2]
    r=Q.one((80,30,True,p,x,False)); return dict(min=r["min"],bites=r["bites"])
def main():
    H.shape(); g=np.random.default_rng(7); X=[dict(x,cap=float(c)) for x,c in zip(B.draws(N),Q.CAP[0]+(Q.CAP[1]-Q.CAP[0])*(g.permutation(N)+g.random(N))/N)]; K=[(w,C,p) for w in("kg","min") for C in INLET for p in D.PUSH]; J=[(*k,x) for k in K for x in [Q.MID,*X]]; o=dict(made_from=leg.fingerprint(),kind="computed",extra_heat_W=dict(H.EXTRA),draws=N,kg={},minutes_80_kg={})
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",3))) as P: R=P.map(one,J,chunksize=2)
    for i,(w,C,p) in enumerate(K):
        r=R[i*(N+1):(i+1)*(N+1)]; v=np.array([q[w] for q in r[1:]],float); b=[q["bites"] for q in r[1:]]; o["kg" if w=="kg" else "minutes_80_kg"][f"inlet {C} C, {p} Nm/kg"]=dict(middle=round(float(r[0][w])),ended_by=r[0]["bites"],of_95_in_100=round(float(np.percentile(v,5))),sure_between=B.sure(v),first={str(n):b.count(n) for n in sorted(set(b),key=str)})
    return o
def check():
    F=json.load(open(HERE+"/inlet.json")); H.shape(); bad=[]; a=one(("min",40,1.2,Q.MID))["min"]
    for ok,x in((F["made_from"]==leg.fingerprint(),"inlet.json is from the solids as they are now"),(abs(a-F["minutes_80_kg"]["inlet 40 C, 1.2 Nm/kg"]["middle"])<=1,f"80 kg, inlet 40 C: {a:.0f} min as stored")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/inlet.json","w"),indent=1,default=float); [print(s,k,v) for s in("kg","minutes_80_kg") for k,v in o[s].items()]
