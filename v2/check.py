"""python v2/check.py [module]     overlaps between pieces of different modules (or, with a module name, only those that involve it), and pieces that touch nothing.
Uses the meshes in ~/v2/out, or in $V2_OUT. An overlap is reported from 3 mm3 and 5 % of the smaller piece up; screws in what they are screwed into are expected and listed apart."""
import sys,os
_h=os.path.dirname(os.path.abspath(__file__)); _p=sys.path[:]; sys.path[:]=[q for q in _p if os.path.abspath(q or ".")!=_h]
import socket,logging.handlers      # Python's own, fetched before our v2/socket.py (the leg's socket) can stand in its way
sys.path[:]=_p
import sys,os,json,time,numpy as np, manifold3d as m3
ONLY=bool(os.environ.get("OVERLAPS_ONLY"))      # skips the search for floating pieces
H=os.path.dirname(os.path.abspath(__file__)); O=os.path.expanduser(os.environ.get("V2_OUT") or "~/v2/out"); me=sys.argv[1] if len(sys.argv)>1 else None; t0=time.time()
FAST=("screw","bolt","pin","dowel","insert","rivet","nut","stud","thread","tie","solder"); P=[]
def man(V,F):
    for d in (4,3,2):      # weld the seams between faces, coarser if the fine weld leaves the mesh open
        U,inv=np.unique(np.round(V,d),axis=0,return_inverse=True); f=inv.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
        try: m=m3.Mesh(U.astype("f4"),f.astype("u4")); m.merge(); q=m3.Manifold(m)
        except Exception: continue
        if q.status()==m3.Error.NoError and q.volume()>0: return q
    return None
bad=[]
for M in sorted(f[:-5] for f in os.listdir(H+"/out") if f.endswith(".json")):
    if not os.path.exists(f"{O}/{M}.npz"): continue
    Z=np.load(f"{O}/{M}.npz")
    for p in json.load(open(f"{H}/out/{M}.json"))["parts"]:
        if p["id"]+":v" not in Z: continue
        V,F=Z[p["id"]+":v"],Z[p["id"]+":f"]; B=None
        for k,t in enumerate(np.array(p["T"]).reshape(-1,3,4)):
            W=V@t[:,:3].T+t[:,3]; P.append(dict(m=M,i=p["id"],k=k,V=V,F=F,t=t,lo=W.min(0),hi=W.max(0),key=(M,p["id"])))
C={}
def solid(q):
    if q["key"] not in C:
        C[q["key"]]=man(q["V"],q["F"])
        if C[q["key"]] is None: bad.append("/".join(q["key"]))
    s=C[q["key"]]; return None if s is None else s.transform(q["t"])
lo=np.array([q["lo"] for q in P]); hi=np.array([q["hi"] for q in P]); n=len(P); hits={}; touch=np.zeros(n,bool); fast=lambda q:any(w in q["i"] for w in FAST)
BIG=float(os.environ.get("MIN_SIZE","0")); big=np.linalg.norm(hi-lo,axis=1)>=BIG      # MIN_SIZE=12 leaves out small pieces: a quick look at the whole leg
want=[i for i in range(n) if (me is None or P[i]["m"]==me) and big[i]]
for i in want:
    near=np.where(((lo-.25<=hi[i])&(hi+.25>=lo[i])).all(1))[0]; a=None
    for j in near:
        if not big[j] or j==i or (me is None and P[j]["m"]==P[i]["m"] and touch[i]): continue
        if P[j]["m"]==P[i]["m"]:
            if ONLY: continue
            if touch[i]: continue
            a=a or solid(P[i]); b=solid(P[j]); touch[i]|=a is None or b is None or a.min_gap(b,.3)<.25; continue
        if me is None and j<i: continue
        a=a or solid(P[i]); b=solid(P[j])
        if a is None or b is None: continue
        v=(a^b).volume()
        if v>0 or a.min_gap(b,.3)<.25: touch[i]=touch[j]=True
        if v>3 and v>.05*min(a.volume(),b.volume()): k=(P[i]["m"]+"/"+P[i]["i"],P[j]["m"]+"/"+P[j]["i"],fast(P[i]) or fast(P[j])); h=hits.setdefault(k,[0,0.]); h[0]+=1; h[1]=max(h[1],v)
    if time.time()-t0>float(os.environ.get("CHECK_S","240")): print("stopped by the clock"); break
print(f"{n} pieces in {len({q['m'] for q in P})} modules, {time.time()-t0:.0f} s"); g=sorted(((h[1],k,h[0]) for k,h in hits.items() if not k[2]),reverse=True); print("OVERLAPS",len(g)); [print(f"  {v:8.0f} mm3  {k[0]}  x  {k[1]}  ({c})") for v,k,c in g[:40]]
s=sorted(((h[1],k,h[0]) for k,h in hits.items() if k[2]),reverse=True); print("fasteners inside something",len(s),"(expected; largest:",[f"{k[0]} in {k[1]} {v:.0f}" for v,k,c in s[:4]],")")
fl={}; [fl.setdefault(P[i]["m"]+"/"+P[i]["i"],[]).append(P[i]["k"]) for i in want if not touch[i]]; ONLY or print("TOUCH NOTHING",sum(map(len,fl.values())),"pieces:",", ".join(f"{k} x{len(v)}" for k,v in list(fl.items())[:40])); print("open meshes, not checked:",sorted(set(bad))[:20])
