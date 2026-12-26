"""Does a changed kit.py really give new shapes, although a section keeps some on disk?   python order/tests/test_keep.py [-j 5] [--only knee,ankle] FOLDER
FOLDER: a new empty folder; the scripts of this tree are copied into it, nothing here is touched. On the farm: five processors, up to an hour.
For each section that keeps shapes:
  first     drawn with kit.py as it is, in an empty home: fills the drawers
  warm      kit.py's round bars made 0.02 mm thicker, drawn in the SAME home
  cold      the same changed kit.py in an empty home: what is right
  off       the changed kit.py in the first home with V2_KEEP=0
Every kind of 'warm' and of 'off' must equal 'cold'. A kind that does not is an old shape in a new drawing. At least one kind of 'cold' must differ from 'first', or the case says nothing.
Neighbours come from v2/mesh as packed and stay the same throughout. Not tested: a change of layout.py that moves shapes, and solids that come out different by chance (then 'cold' is drawn twice: see 'again')."""
import os,sys,json,shutil,subprocess,argparse,time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if not os.environ.get("FARM_CPUS"): sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+"/../../v2"); import slot; HELD=slot.slot("check"); HELD.__enter__()      # one heavy job at a time on a shared computer
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); ALL="knee ankle battery covers loom".split()
A=argparse.ArgumentParser(); A.add_argument("folder"); A.add_argument("--only",default=",".join(ALL)); A.add_argument("-j",type=int,default=5); a=A.parse_args(); T=os.path.abspath(a.folder); os.makedirs(T,exist_ok=True)
if os.listdir(T): sys.exit("the folder is not empty")
WAS="def cyl(r,h,z=0): return Pos(0,0,z)*Cylinder(r,h,"; NOW="def cyl(r,h,z=0): return Pos(0,0,z)*Cylinder(r+.02,h,"
def tree(m,change):
    t=f"{T}/{m}-{'new' if change else 'old'}"
    if not os.path.exists(t):
        shutil.copytree(R+"/v2",t+"/v2",ignore=shutil.ignore_patterns("__pycache__")); os.makedirs(t+"/analysis"); shutil.copytree(R+"/analysis/leg2",t+"/analysis/leg2",ignore=shutil.ignore_patterns("__pycache__")); shutil.copytree(R+"/order",t+"/order",ignore=shutil.ignore_patterns("__pycache__","tests"))
        if change: s=open(t+"/v2/kit.py").read(); assert s.count(WAS)==1,"cyl() in kit.py has another form now: change this test"; open(t+"/v2/kit.py","w").write(s.replace(WAS,NOW))
    return t
def draw(m,what,change,home,**env):
    t=tree(m,change); h=f"{T}/{m}-home-{home}"; o=h+"/v2/out"; e=dict(os.environ,HOME=h,SLOT_HELD="1",PYTHONDONTWRITEBYTECODE="1",OMP_NUM_THREADS="1",**env); e.pop("V2_OUT",None); [e.pop(k,None) for k in("V2_KEEP",) if k not in env]; s=time.time()
    with open(f"{T}/{m}-{what}.log","w") as log:
        if not os.path.exists(o): os.makedirs(o); subprocess.run([sys.executable,"v2/meshes.py","unpack"],cwd=t,env=e,stdout=log,stderr=log,check=True)
        if m!="covers": os.path.exists(f"{o}/{m}.npz") and os.remove(f"{o}/{m}.npz")
        c=subprocess.run([sys.executable,"-u",f"v2/{m}.py"],cwd=t,env=e,stdout=log,stderr=log).returncode
    f=f"{o}/{m}.npz"
    if not os.path.exists(f) or os.path.getmtime(f)<s: return None,f"{what}: code {c}, no solids: see {m}-{what}.log"
    z=np.load(f); K={}
    for p in json.load(open(f"{t}/v2/out/{m}.json"))["parts"]: i=p["id"]; K[i]=(p["vol_mm3"],z[i+":v"],np.array(p["T"])) if i+":v" in z.files else (p["vol_mm3"],None,np.array(p["T"]))
    return K,f"{what} {time.time()-s:.0f} s"+(f" (code {c})" if c else "")
def far(x,y):
    """greatest distance from a corner of one mesh to the nearest of the other: the kernel hands out the faces of printed text in another order each time, which is no other shape"""
    if x.shape==y.shape and abs(x-y).max()<=2e-3: return 0.
    from scipy.spatial import cKDTree as KD; return max(KD(x).query(y)[0].max(),KD(y).query(x)[0].max())
def differ(a,b): return sorted(set(a)^set(b))+sorted(i for i in set(a)&set(b) if abs(a[i][0]-b[i][0])>.011+1e-6*abs(b[i][0]) or a[i][2].shape!=b[i][2].shape or abs(a[i][2]-b[i][2]).max()>2e-3 or (a[i][1] is None)!=(b[i][1] is None) or a[i][1] is not None and far(a[i][1],b[i][1])>2e-3)
def committed(m):
    """the packed solids as they lie in this tree"""
    z=np.load(f"{R}/v2/mesh/{m}.npz"); K={}
    for p in json.load(open(f"{R}/v2/out/{m}.json"))["parts"]: i=p["id"]; v=z[i+":v"] if i+":v" in z.files else None; K[i]=(p["vol_mm3"],v/1000. if v is not None and v.dtype.kind=="i" else v,np.array(p["T"]))
    return K
def case(m):
    say=[]; K={}
    for what,ch,home,env in(("first",0,"a",{}),("cold",1,"b",{}),("warm",1,"a",{}),("off",1,"a",dict(V2_KEEP="0")),("again",1,"c",{})):
        K[what],t=draw(m,what,ch,home,**env); say.append(t)
        if K[what] is None: return m,False,say
    d=differ(K["first"],committed(m)); say.append("told, not judged: against the packed solids of this tree, 'first' "+(f"differs in {len(d)} kinds: {', '.join(d[:12])}" if d else "is the same in every kind"))
    new=differ(K["first"],K["cold"]); luck=set(differ(K["again"],K["cold"])); say.append(f"{len(new)} of {len(K['cold'])} kinds change with kit.py; {len(luck)} come out different by themselves"); ok=bool(set(new)-luck)
    for what in("warm","off"): old=[i for i in differ(K[what],K["cold"]) if i not in luck]; ok&=not old; say.append(f"{what}: "+(f"{len(old)} OLD SHAPES: {', '.join(old[:12])}" if old else "every shape is new"))
    return m,ok,say
bad=0
with ThreadPoolExecutor(a.j) as X:
    for m,ok,say in X.map(case,a.only.split(",")): bad+=not ok; print("ok   " if ok else "WRONG",m,"|"," | ".join(say),flush=True)
print(f"{len(a.only.split(','))} sections, {bad} wrong"); sys.exit(bad>0)
