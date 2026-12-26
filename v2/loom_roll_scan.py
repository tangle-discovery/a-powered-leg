"""python v2/loom_roll_scan.py [processes]     where to clip the thigh's flat cable: tries places and turns of the two clips, ranks them by the tightest bend anywhere in the travel among those that keep 1 mm at the ribbon's edges; also shows the greatest change of curvature a place sees. Uses v2/loom_roll.py and v2/loom_life.py; prints, writes nothing."""
import os,sys; os.environ.setdefault("OMP_NUM_THREADS","1"); _h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,_h)
import numpy as np, loom_roll as Q, loom_life as I; from multiprocessing import Pool
F=None
def one(p):
    global F
    import loom_route as W
    if F is None: F=W.Field(skip=("loom",))
    try:
        L,h,out=Q.solve(39.,*p); m=len(out)//2; sh=[(t,np.c_[P[:,0],np.full(len(P),39.),P[:,1]+500]) for t,P in out[:m+1]]; c=9.; k=0.
        for t,V in sh:
            k=max(k,np.linalg.norm(V[:-2]-2*V[1:-1]+V[2:],axis=1).max()/h**2)
            for dy in(-Q.HALF+Q.D/2,Q.HALF-Q.D/2): c=min(c,float(F.dist(V+np.array([0,dy,0]),(float(t),0.))[0][3:-3].min())-Q.D/2)
        w=I.change([P for t,P in sh if t<=64]).max(); f=I.change([P for t,P in sh]).max(); return p,round(c,2),round(1/k,1),round(1/w,1),round(1/f,1),round(max(np.linalg.norm(P-out[-1-i][1],axis=1).max() for i,(t,P) in enumerate(out)),1),round(L,1)
    except Exception as e: return p,-9.,0.,0.,0.,str(e)[:60],0.
if __name__=="__main__":
    import loom_field_check as X; X.must()
    P=[(ri,ro,S,T,l,a,b) for ri,ro in((42.,55.),(40.,56.),(42.,58.)) for S in(158.,165.,172.) for T in(94.,100.,106.) for l in(6.,11.,16.) for a in(0.,15.) for b in(-15.,0.,15.)]; R=[]
    with Pool(int(sys.argv[1]) if len(sys.argv)>1 else 3) as q:
        for r in q.imap_unordered(one,P): R.append(r); print(r,flush=True)
    print("BEST (ri ro S T0 lead tilt tilt | room at the edges | tightest bend | change in walking as radius | over the whole travel | out against back | length)"); [print(r) for r in sorted([r for r in R if r[1]>=1.],key=lambda r:-r[2])[:12]]; print(len(R),"tried,",sum(r[1]>=1. for r in R),"with 1 mm or more")
