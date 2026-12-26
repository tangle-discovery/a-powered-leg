"""How much metal stands round every thread?   python making/thread_wall.py [section ...]
An overlap check cannot see a tapped hole that has broken out through the side of its part. For every fit of kind 'thread' in order/*.json this finds the axis
of the thread from the solids (V2_OUT, else ~/v2/out), cuts across it every 0.25 mm and looks outwards from the thread in 36 directions:
 round   share of the full turn that has metal behind it, mean over the engaged length (100 % is a whole thread)
 wall    thinnest metal outside the thread over the best half of its length, in thread diameters
 length  engaged length, in thread diameters; whole: the part of it with metal all round
Flagged: whole under 0.8 diameters and under four fifths of the length, wall under 0.25 diameters (a standard hexagon nut has about 0.3), length under 0.5. A flag is a question to the owner, not a verdict: strength is not computed here.
Ends with code 1 while a flag has no reason beside it in making/thread_reasons.json (a nut, an insert, a sheet, a cover)."""
import os,sys,json,glob; import numpy as np, manifold3d as m3
from shapely.geometry import Polygon,LineString,Point
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); O=os.environ.get("V2_OUT") or os.path.expanduser("~/v2/out"); MOD={}
def solid(V,F):
    for d in(4,3,2):
        U,i=np.unique(np.round(V,d),axis=0,return_inverse=True); f=i.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; q=m3.Mesh(U.astype("f4"),f.astype("u4")); q.merge(); m=m3.Manifold(q)
        if m.status()==m3.Error.NoError and m.volume()>0: return m
def pieces(name):
    M,i=name.split("/")
    if M not in MOD: MOD[M]=(np.load(f"{O}/{M}.npz"),{p["id"]:p for p in json.load(open(f"{H}/v2/out/{M}.json"))["parts"]})
    Z,P=MOD[M]
    if i not in P: return []
    if name not in MOD: v=Z[i+":v"]; s=solid(v/1000. if v.dtype.kind in "iu" else v,Z[i+":f"]); MOD[name]=[(s.transform(t),t) for t in np.array(P[i]["T"],float).reshape(-1,3,4)] if s else []
    return MOD[name]
def axis(q,Ts):
    """the line that sees the corners of the shared shell on two circles only"""
    X=q.to_mesh().vert_properties[:,:3].astype(float); c=X.mean(0); C=[(t[:,k]/np.linalg.norm(t[:,k]),t[:,3]) for t in Ts for k in(2,1,0)]; U=np.linalg.svd(X-c,full_matrices=False)[2]; C+=[(u,None) for u in [t[:,k] for t in Ts for k in(2,1,0)]+list(U)]
    best=(0,)
    for u,o in C:
        u=u/np.linalg.norm(u); e=np.cross(u,[1,0,0] if abs(u[0])<.8 else [0,1,0]); e/=np.linalg.norm(e); g=np.cross(u,e); P=np.c_[X@e,X@g]
        if o is None:                                                       # circle through the outermost corners
            m=P.mean(0); k=np.linalg.norm(P-m,axis=1)>=np.percentile(np.linalg.norm(P-m,axis=1),60); A=np.c_[2*P[k],np.ones(k.sum())]; m=np.linalg.lstsq(A,(P[k]**2).sum(1),rcond=None)[0][:2]
        else: m=np.array([o@e,o@g])
        r=np.linalg.norm(P-m,axis=1); s=float(((r<r.min()+.06)|(r>r.max()-.06)).mean())-(r.max()-r.min())/max(r.max(),1e-9)*.3
        if .4<r.max()<=np.ptp(P,axis=0).max() and s>best[0]:   # a circle wider than twice the shell is a straight edge, not a thread
            best=(s,u,e,g,m,float(r.min()),float(r.max()))
    return best
def _region(L):
    A=None
    for p in sorted((Polygon(p).buffer(0) for p in L if len(p)>2),key=lambda q:-q.area): A=p if A is None else A.symmetric_difference(p)
    return A
def one(q,A,B):
    s=axis(q,(A[1],B[1]))
    if s[0]<.35: return None
    _,u,e,g,m,r0,r1=s; R=np.c_[np.array([e,g,u]),-np.array([m[0],m[1],0.])]; qa=q.transform(R); a,b=A[0].transform(R),B[0].transform(R); bb=qa.bounding_box(); z=np.arange(bb[2]+.1,bb[5]-.05,.25); z=z if len(z) else np.array([(bb[2]+bb[5])/2]); H_=np.arange(36)*np.pi/18; out=[]
    for k in z:
        S=[_region(p.slice(float(k)).to_polygons()) for p in(a,b)]
        if S[0] is None or S[1] is None: continue
        n=[sum(p.contains(Point((r1+.04)*np.cos(h),(r1+.04)*np.sin(h))) for h in H_) for p in S]; out.append((S[int(n[1]>n[0])],max(n)))
    if not out: return None
    W=[]
    for S,_ in out:
        w=[]
        for h in H_:
            d=np.array([np.cos(h),np.sin(h)]); L=LineString([d*(r1+.03),d*(3*r1+.03)]).intersection(S); G=[L] if L.geom_type=="LineString" else [x for x in getattr(L,"geoms",[]) if x.geom_type=="LineString"]; w.append(max([x.length for x in G if not x.is_empty and np.linalg.norm(np.array(x.coords[0])-d*(r1+.03))<.02 or not x.is_empty and np.linalg.norm(np.array(x.coords[-1])-d*(r1+.03))<.02]+[0.]))
        W.append(w)
    W=np.array(W); full=(W>.02).mean(1); lo=np.sort(W.min(1))[len(W)//2:]; D=2*r1; z95=float((full>.95).sum())*.25/D
    return dict(d=round(D,2),round_=round(float(full.mean()),3),wall=round(float(lo.min())/D,2),length=round(float(len(W)*.25/D),2),whole=round(z95,2),at=[round(float(v),1) for v in (np.array([e,g,u]).T@np.array([m[0],m[1],float(z.mean())]))])
if __name__=="__main__":
    want=sys.argv[1:]; done=set(); rows=[]; bad=[]
    for p in sorted(glob.glob(H+"/order/*.json")):
        d=json.load(open(p))
        for f in d.get("fits",[]) if isinstance(d,dict) else []:
            key=tuple(sorted((f["a"],f["b"])))
            if f.get("kind")!="thread" or key in done or want and not any(k.split("/")[0] in want for k in key): continue
            done.add(key); A,B=pieces(f["a"]),pieces(f["b"]); n=0
            for i,a in enumerate(A):
                for j,b in enumerate(B):
                    if a[0].min_gap(b[0],.01)>0: continue
                    q=a[0]^b[0]
                    if q.volume()<.02: continue
                    n+=1; r=one(q,a,b)
                    if r is None: bad.append(f"{f['a']}[{i}] | {f['b']}[{j}]: no thread axis found"); continue
                    rows.append((f"{f['a']}[{i}] | {f['b']}[{j}]",r))
            if not n: bad.append(f"{f['a']} | {f['b']}: nothing touches")
    flag=lambda r:[t for t,k in(("BROKEN OUT",r["whole"]<min(.8,.8*r["length"])),("thin",r["wall"]<.25),("short",r["length"]<.5)) if k]
    WHY={(tuple(sorted((q["a"],q["b"])))):q for q in json.load(open(H+"/making/thread_reasons.json"))["rows"]}; open_=0
    for n,r in sorted(rows,key=lambda q:(not flag(q[1]),q[1]["round_"],q[1]["wall"])):
        k=tuple(sorted(x.split("[")[0] for x in n.split(" | "))); q=WHY.get(k); fl=flag(r); left=[f for f in fl if not q or f not in q["flags"]]; open_+=bool(left)
        print(f"{n:64s} M{r['d']:<5g} round {100*r['round_']:5.1f} %  wall {r['wall']:.2f} d  length {r['length']:.2f} d, whole {r['whole']:.2f} d  at {r['at']}  {' '.join(left)}"+(f"  ({' '.join(f for f in fl if f not in left)}: {q['why']})" if len(left)<len(fl) else ""))
    print("not judged:" if bad else "",*bad,sep="\n  "); print(f"{len(rows)} threads, {open_} flagged without a written reason, {sum(bool(flag(r)) for _,r in rows)-open_} with one; not judged {len(bad)}"); sys.exit(open_>0)
