"""python v2/loom_field_check.py     is the distance measure of the loom right?
wall()    a wall of known place, set at five places inside a grid cell, read from five distances and from inside: the average error must be under a tenth of a cell, a single one under half a cell. v2/loom_rod.py and v2/loom_roll_scan.py run it first and stop when it fails. (Until December 24 the measure ran to the middle of the first filled cell and gave half a cell too much room.)
Solids    exact distance from a point to the drawn solids themselves, by triangle, in any pose: used to measure the worst gaps of each cable once more."""
import os,sys,json; _h=os.path.dirname(os.path.abspath(__file__)); sys.path.append(_h); import numpy as np, numba as nb, loom_route as W
ERR=lambda:.15*W.H/.4; TOL=.2                                                  # the grid's own error; a cable's thickness and lay, assumed
def wall():
    q=[(x,y,z) for x in(-5.,25.) for y in(-31.5,-20.) for z in(286.,331.)]; f=[(0,1,3),(0,3,2),(4,6,7),(4,7,5),(0,4,5),(0,5,1),(2,3,7),(2,7,6),(0,2,6),(0,6,4),(1,5,7),(1,7,3)]; T=np.array([[q[i] for i in t] for t in f],float); g=np.array([-1.,-.5,.3,.6,1.,2.,3.]); e=[]; ex=[]
    old=os.environ.get("LOOM_FIELD"); os.environ["LOOM_FIELD"]=os.path.join(os.path.expanduser(old or "~/v2/loom/field"),"wall")
    try:
        for s in np.arange(0,W.H,W.H/5):
            U=T+np.array([0,s,0]); P=np.c_[np.full(len(g),9.3),-31.5+s-g,np.full(len(g),310.3)]; F=W.Field(skip=tuple(x[:-5] for x in os.listdir(_h+"/out") if x.endswith(".json")),extra=[("shank",U)]); e.append(F.dist(P)[0]-g); ex.append(np.array([_near(p,U)[0]*(-1 if _in(p,U) else 1) for p in P])-g)
    finally: os.environ.pop("LOOM_FIELD") if old is None else os.environ.__setitem__("LOOM_FIELD",old)
    e=np.array(e); r=dict(cell=W.H,mean=round(float(e.mean()),3),worst=round(float(np.abs(e).max()),3),exact_worst=round(float(np.abs(ex).max()),6)); r["ok"]=bool(abs(r["mean"])<.1*W.H and r["worst"]<=.5*W.H and r["exact_worst"]<1e-3); return r
def must():
    r=wall(); print("wall test of the distance measure:",r,flush=True)
    if not r["ok"]: sys.exit("the distance measure is wrong: nothing is solved with it")
@nb.njit(cache=True)
def _near(p,T):
    """least distance from p to the triangles, and which one (Ericson, closest point on a triangle)"""
    best=1e18; bi=-1
    for i in range(len(T)):
        a,b,c=T[i,0],T[i,1],T[i,2]; ab=b-a; ac=c-a; ap=p-a; d1=(ab*ap).sum(); d2=(ac*ap).sum()
        if d1<=0 and d2<=0: q=a
        else:
            bp=p-b; d3=(ab*bp).sum(); d4=(ac*bp).sum()
            if d3>=0 and d4<=d3: q=b
            else:
                vc=d1*d4-d3*d2
                if vc<=0 and d1>=0 and d3<=0: q=a+ab*(d1/(d1-d3)) if d1!=d3 else a
                else:
                    cp=p-c; d5=(ab*cp).sum(); d6=(ac*cp).sum()
                    if d6>=0 and d5<=d6: q=c
                    else:
                        vb=d5*d2-d1*d6
                        if vb<=0 and d2>=0 and d6<=0: q=a+ac*(d2/(d2-d6)) if d2!=d6 else a
                        else:
                            va=d3*d6-d5*d4
                            if va<=0 and d4-d3>=0 and d5-d6>=0: s=(d4-d3)+(d5-d6); q=b+(c-b)*((d4-d3)/s) if s>0 else b
                            else: s=va+vb+vc; q=a+ab*(vb/s)+ac*(vc/s) if s!=0 else a
        d=((p-q)**2).sum()
        if d<best: best=d; bi=i
    return np.sqrt(best),bi
@nb.njit(cache=True)
def _in(p,T):
    """is p inside: counts the crossings of a slanted line"""
    d=np.array([.0137,.0211,1.]); n=0
    for i in range(len(T)):
        a=T[i,0]; e=T[i,1]-a; f=T[i,2]-a; h=np.array([d[1]*f[2]-d[2]*f[1],d[2]*f[0]-d[0]*f[2],d[0]*f[1]-d[1]*f[0]]); g=(e*h).sum()
        if abs(g)<1e-14: continue
        s=p-a; u=(s*h).sum()/g
        if u<0 or u>1: continue
        q=np.array([s[1]*e[2]-s[2]*e[1],s[2]*e[0]-s[0]*e[2],s[0]*e[1]-s[1]*e[0]]); v=(d*q).sum()/g
        if v<0 or u+v>1: continue
        if (f*q).sum()/g>0: n+=1
    return n%2==1
class Solids:
    def __init__(s,skip=("loom",),drop=lambda m,i:False,regroup=lambda m,p:p["group"]):
        s.q=[]
        for M in sorted(f[:-5] for f in os.listdir(_h+"/out") if f.endswith(".json")):
            if M in skip: continue
            Z=np.load(f"{W.O}/{M}.npz")
            for p in json.load(open(f"{_h}/out/{M}.json"))["parts"]:
                if drop(M,p["id"]) or p["id"]+":v" not in Z: continue
                for t in np.array(p["T"]).reshape(-1,3,4): T=(Z[p["id"]+":v"]@t[:,:3].T+t[:,3])[Z[p["id"]+":f"]].astype(float); s.q.append((M+"/"+p["id"],regroup(M,p),T.reshape(-1,3).min(0),T.reshape(-1,3).max(0),T))
    def gap(s,p,pose,reach=4.):
        """(distance of point p to the nearest solid, minus inside; its name) in this pose"""
        best=(reach,"nothing near"); C={}
        for n,g,lo,hi,T in s.q:
            if g not in C: R,c=W.motion(g,pose); C[g]=(np.asarray(p,float)-c)@R
            x=C[g]
            if (x<lo-reach).any() or (x>hi+reach).any(): continue
            m=((T.min(1)<x+reach)&(T.max(1)>x-reach)).all(1); d=_near(x,T[m])[0] if m.any() else reach
            if ((x>lo)&(x<hi)).all() and _in(x,T): d=-(d if m.any() else reach)
            if d<best[0]: best=(float(d),n)
        return best
if __name__=="__main__": r=wall(); print(r); sys.exit(not r["ok"])
