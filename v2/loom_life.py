"""python v2/loom_life.py [rod_paths.json]     how many bends does the copper bear, place by place, in every cable that moves?
Life against strain range: Manson's universal slopes as printed in NASA TN D-7532 (Nachtigall 1974, equations 2a to 2c) with the values measured there on annealed copper in air at 300 K (table III): https://ntrs.nasa.gov/citations/19740008106
Strain range at a place = (half the thickness + distance off the middle) x (greatest less least curvature THERE over the travel, bends to the other side counted with their sign). Not 'from straight to the smallest radius and back': a rolling loop gives each place its own change.
Bars 6.35 mm thick were tested there, to about 1e5 cycles: no fine wire, no foil; beyond 1e5 the formula is stretched past its data. Copper strands are taken to slide on each other (grip 1); grip 3 is an assumed bad case.
Strides a year are assumed (1.5 million), so are the full bends (sitting down, 100 a day). Damage adds up by Miner's rule. Nothing here has been built. Writes v2/loom_life.json."""
import json,os,sys,numpy as np; from scipy.optimize import brentq
_h=os.path.dirname(os.path.abspath(__file__)); SU,E,D=206.8,113700.,2.0; STRIDES=1.5e6; FULL=36500.
strain=lambda N:3.5*SU/E*N**-.12+D**.6*N**-.6
def life(e): return 10**brentq(lambda q:strain(10**q)-e,.1,40) if e>1e-7 else 1e40
def curv(P):
    """curvature as two components in a frame carried along without turning"""
    P=np.asarray(P,float); d=np.diff(P,axis=0); l=np.linalg.norm(d,axis=1); T=d/l[:,None]; u=np.array([0,1.,0]) if abs(T[0,1])<.9 else np.array([1.,0,0]); u=u-T[0]*(u@T[0]); u/=np.linalg.norm(u); K=[]
    for a,b,h in zip(T[:-1],T[1:],(l[1:]+l[:-1])/2):
        u2=u-b*(u@b) if (a@b)<0 else u-(u@b)/(1+a@b)*(a+b); u2/=np.linalg.norm(u2); k=(b-a)/h; m=(u+u2)/2; w=(a+b)/2; w/=np.linalg.norm(w); K.append((k@m,k@np.cross(w,m))); u=u2
    return np.array(K)
def change(shapes):
    """greatest distance between the curvatures any two poses give the same place"""
    K=np.array([curv(P) for P in shapes]); r=np.array([np.linalg.norm(K[:,None,i]-K[None,:,i],axis=2).max() for i in range(K.shape[1])]); return r
if __name__=="__main__":
    out={}; J=json.load(open(_h+"/loom_roll.json")); ps=J["paths"]; pick=lambda lo,hi:change([ps[t] for t in ps if lo<=int(t)<=hi])
    full,walk,stance=pick(0,113),pick(0,64),pick(0,20); print("thigh ribbon, change of curvature at the worst place, as a radius: whole travel %.2f (place %d), walking 0 to 64 %.2f (place %d), stance 0 to 20 %.2f (place %d) mm"%tuple(q for a in(full,walk,stance) for q in(1/a.max(),a.argmax())))
    rows=[]
    for what,t,off,g in(("strand 0.08",.08,0,1),("strand 0.05",.05,0,1),("strand 0.05",.05,0,3),("foil 0.012, exactly in the middle",.012,0,1),("foil 0.012, 0.003 off",.012,.003,1),("foil 0.012, 0.005 off",.012,.005,1),("foil 0.012, 0.010 off",.012,.010,1),("foil 0.009, 0.005 off",.009,.005,1)):
        c=g*t/2+off; dmg=np.array([STRIDES/life(c*w)+STRIDES/life(c*s)+FULL/life(c*f) for w,s,f in zip(walk,stance,full)]); i=int(dmg.argmax()); r=dict(what=what,grip=g,place=i,walking_strain_range_percent=round(100*c*walk[i],3),walking_bends=float(f"{life(c*walk[i]):.2g}"),full_strain_range_percent=round(100*c*full[i],3),full_bends=float(f"{life(c*full[i]):.2g}"),years=float(f"{1/dmg[i]:.2g}"),days=float(f"{365/dmg[i]:.2g}")); rows.append(r); print(r)
    out["thigh"]=rows
    p=sys.argv[1] if len(sys.argv)>1 else _h+"/loom_rod_paths.json"
    if os.path.exists(p):
        rows=[]
        for c in json.load(open(p)):
            if c["stiffness"]!=1: continue
            r=change([q["path"] for q in c["poses"]]); i=int(r.argmax()); e=[g*.04*r[i] for g in(1,3)]; n=[life(q) for q in e]
            rows.append(dict(cable=c["cable"],move=c["move"],travel=[c["poses"][0]["pose"],max((q["pose"] for q in c["poses"]),key=abs)],change_as_radius=round(1/r[i],1),place=round(i/len(r),2),strain_range_percent=round(100*e[0],3),bends=float(f"{n[0]:.2g}"),days_if_every_stride=float(f"{365*n[0]/STRIDES:.2g}"),days_if_strands_grip=float(f"{365*n[1]/STRIDES:.2g}"))); print(rows[-1])
        out["rods_strand_0.08"]=rows
    json.dump(dict(source="https://ntrs.nasa.gov/citations/19740008106",strides=STRIDES,full_bends=FULL,**out),open(_h+"/loom_life.json","w"),indent=1)
