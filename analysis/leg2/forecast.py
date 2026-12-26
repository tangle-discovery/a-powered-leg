"""What we expect of the next full run, written down before it: the quick sum of top_open.py for the shut knee top, with everything added that has been learnt since the weights quoted today.
python forecast.py            the quick sum, a minute; writes forecast.json only if there is none: it must stay as it was before the full run
Added one after another: ordinary grease 0.15 W/mK; brake 3.8 W (2.5 A, warm, with its switch); boards 3.6 W; the weaker right side's air for the guard. Knee can: as today, or without fan air. Solids 6a0df59; computed, nothing built."""
import sys,json,os,multiprocessing as mp
import leg,heat as H,frame_metal as F,top_open as T
from leg import HERE
ADD=("shut","+ grease 0.15","+ brake 3.8 W","+ boards 3.6 W","+ right side's air"); PB=H.D.A["P_board"]; BW=H.BRAKE["W"]
F.JT["ordinary"]={j:F.joint(j,.15,1e-4,dict(knee=.27,ankle=.11)) for j in F.RING}; F.JT["heat grease"]={j:F.joint(j,1.,1e-4,dict(knee=.27,ankle=.11)) for j in F.RING}
put_=F.put; NOWJ=[None]; F.put=lambda n,jn:put_(n,NOWJ[0])
def one(j):
    n,knee,p=j; NOWJ[0]="ordinary" if n>=1 else "heat grease"; H.BRAKE["W"]=3.8 if n>=2 else BW; H.D.A["P_board"]=3.6 if n>=3 else PB; T.RUN["shut"]["share"]=.76 if n>=4 else .90        # right guard 0.32 to 0.41 l/s of 0.86 to 1.06: as if both sides had that
    return j,T.one(("shut",knee,1,p))[1]
def main():
    F.ready(); r={}
    with mp.get_context("fork").Pool(4) as P:
        for (n,k,p),x in P.imap(one,[(n,k,p) for n in range(5) for k in(1.,0.) for p in(1.2,1.51)],1): r[f"{ADD[n]}, knee can {'as today' if k else 'without air'}, {p} Nm/kg"]=x
    return r
if __name__=="__main__":
    r=main(); [print(k,v["heaviest"],v["heaviest_by_mean_guard"],v["at"][69]) for k,v in r.items()]
    f=HERE+"/forecast.json"
    if not os.path.exists(f): json.dump(dict(made_from=leg.fingerprint(),kind="computed",rows=r),open(f,"w"),indent=1,default=float)
