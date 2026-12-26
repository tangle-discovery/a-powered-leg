"""python walker/check/stairs_sums.py [KG ...]   : what the sums' own full leg (analysis/leg2/full.py, flight) is like while it climbs right after an hour's walk, every 5 s: temperatures, the share of the motors' current each limit leaves, the moments at the peak.
Written to walker/stairs-sums.json for check/stairs_measured.mjs, which lays the same temperatures and shares on the walker's drives. The moments' own formulas are not shared: that is what is compared.
10 % charge, room 30 C, trousers, both fans at full speed, an hour before at 1.2 Nm/kg, all assumed numbers at their middle. Computed, nothing built."""
import sys,os,json,subprocess,tempfile,shutil,atexit
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.dont_write_bytecode=True
# The neighbours write into the working tree while this runs, so it reads a clean copy of one commit: AT=COMMIT (HEAD if nothing is said)
AT=subprocess.run(["git","-C",R,"rev-parse","--short",os.environ.get("AT") or "HEAD"],capture_output=True,text=True,check=True).stdout.strip(); C=tempfile.mkdtemp(dir=os.environ.get("ROOM") or R+"/walker/build"); atexit.register(shutil.rmtree,C,True)
subprocess.run(f"git -C '{R}' archive {AT} analysis/leg2 analysis/gait analysis/air v2/out v2/mesh v2/layout.py order | tar -x -C '{C}'",shell=True,check=True); sys.path.insert(0,C+"/analysis/leg2")
import numpy as np, full as U
from full import B,D,H,V,W
def flight(kg,fresh=False):
    o={**B.opt(B.ARR[B.BEST]),"push":1.2}; up=V.CASES["stair_up"]; rows=[]
    with W.at(o,30.,True):
        p=D.pack(10); t,r,*_=W.go(o,D.soft(V.CASES["level_1.25"]),kg,60,.1 if fresh else 60,np.full(H.NL,30.),dt=20.); cut=None
        for s in range(5,301,5):
            t,r,lim,z,cut=W.go(o,up,kg,10,5/60,t,r,v=.5,dt=5.,f0=cut); q={j:V.worst(z,j) for j in("knee","ankle")}
            rows.append(dict(s=s,**{j:dict(asked=q[j]["peak_asked_Nm"],given=q[j]["given_there_Nm"],share=round(float(cut[j]),4),winding_C=round(float(t[0 if j=="knee" else 2]),1),housing_C=round(float(t[1 if j=="knee" else 3]),1),limits={k:round(float(x),3) for k,x in lim[j].items()}) for j in q},frame_C=round(float(t[4]),1)))
    return dict(pack_10_percent=dict(no_load_V=round(p["V0"],3),ohm=round(p["R"],4)),rows=rows)
if __name__=="__main__":
    U.close(); KG=[int(a) for a in sys.argv[1:]] or [60,70,80,90,100]; head=lambda f:subprocess.run(["git","-C",R,"log","-1","--format=%h",AT,"--",f],capture_output=True,text=True).stdout.strip() or None
    out=dict(about=__doc__.split("\n")[0],commit=AT,air=U.AIR["state"],commits={f:head(f) for f in("analysis/leg2/full.py","analysis/leg2/drive.json","analysis/leg2/air_closed.json","analysis/leg2/mass.json")},by_kg={k:flight(k) for k in KG},fresh={k:flight(k,True) for k in KG}); json.dump(out,open(R+"/walker/stairs-sums.json","w"),indent=0)
    for k,v in [(f"{a} {k}",x) for a in("by_kg","fresh") for k,x in out[a].items()]:
        for q in v["rows"]:
            if q["s"] in(15,60,120,300): print(k,"kg",q["s"],"s",{j:(q[j]["given"],q[j]["asked"],q[j]["share"],q[j]["limits"]) for j in("knee","ankle")},"frame",q["frame_C"])
