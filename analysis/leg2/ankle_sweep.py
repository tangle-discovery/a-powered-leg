"""python analysis/leg2/ankle_sweep.py [step] [--service] [-c OUT]     turns the ankle from 21 toes-down to 21 toes-up on the finished solids and lists everything that bites.
Moves: group foot turns about the ankle axis; the ankle drive (abody, arod) swings about its trunnion and its rod slides, so that the eye stays on the fork pin; the helper spring's sleeve, shoe and discs slide on their line from the angle where the pin meets them. frame, covers, loom, boards and the rest stand still.
Compared: foot against everything, drive and spring against everything that stands still. Rod against drive body is the drive owner's business. Three processes, each a third of the angles. Printed: overlaps from 0.5 mm3 up that are more than at 0 degrees by 0.5 mm3 (what overlaps at rest is the business of v2/pairs.py). Soft things are printed apart.
Past 20 degrees up the front stop is meant to bite: sleeve against stop washer."""
import sys,os,json,time,numpy as np,manifold3d as m3,multiprocessing as mp
from math import *
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0,R+"/v2"); import layout as L; sys.path.pop(0)
O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); t0=time.time(); STEP=float(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1][0]!="-" else 3.; A=np.unique(np.r_[np.arange(-21,21.01,STEP),0.,20.]); SOFT=("boot","gaiter","seal","ring","heel_spring","pad","/ankle_angle","/trunk","oring")
def man(V,F):
    for d in(4,3,2):
        U,i=np.unique(np.round(V,d),axis=0,return_inverse=True); f=i.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
        try: m=m3.Mesh(U.astype("f4"),f.astype("u4")); m.merge(); q=m3.Manifold(m)
        except Exception: continue
        if q.status()==m3.Error.NoError and q.volume()>0: return q
FI,RC,EC,ENG=12.,18.2,5.,0.                                                # the helper spring's numbers, as in v2/ankle.py
wp=lambda a:RC*sin(radians(EC+a-FI)); UP=np.array([-sin(radians(FI)),0,cos(radians(FI))]); share={"spring_sleeve":1.,"spring_shoe":1.}; TILT=json.load(open(R+"/v2/out/ankle.json"))["motion"]["tilt"]; TANG=json.load(open(R+"/v2/out/ankle.json"))["motion"]["angle"]; LEAN={"ankle/"+k for k in("spring_shoe","spring_sleeve","disc_up","disc_down")}      # shoe and sleeve are one glued body that leans about its top as the pin runs on its arc; the discs lean with it
P=[]; mesh={}
for m in L.MODULES:
    if m in(("socket","knee") if "--service" in sys.argv else ("socket","knee","battery","kdrive")): continue
    Z=np.load(f"{O}/{m}.npz")
    for p in json.load(open(f"{R}/v2/out/{m}.json"))["parts"]:
        k=m+"/"+p["id"]; mesh[k]=(Z[p["id"]+":v"],Z[p["id"]+":f"])
        for n,t in enumerate(np.array(p["T"]).reshape(-1,3,4)):
            W=mesh[k][0]@t[:,:3].T+t[:,3]; lo,hi=W.min(0),W.max(0); g=p["group"]; s=share.get(p["id"]) if m=="ankle" else None
            if p["id"] in("disc_up","disc_down"): j=2*n+(p["id"]=="disc_down"); s=1-(j+1)/20
            if lo[2]>(400 if g in("arod","abody") else 330): continue
            c=np.array([[x,y,z] for x in(lo[0],hi[0]) for y in(lo[1],hi[1]) for z in(lo[2],hi[2])]); P.append((k,"spring" if s else g,t,c,s))
def turn(c,a):
    """turn by a degrees, x towards z, about the axis along y through c=(x,z)"""
    k,s=cos(radians(a)),sin(radians(a)); return np.array([[k,0,-s,c[0]-k*c[0]+s*c[1]],[0,1,0,0],[s,0,k,c[1]-s*c[0]-k*c[1]]])
def pose(g,a,s,k=""):
    if g=="foot": return turn((0,L.ANKLE_Z),a)
    if g=="spring":
        T=np.c_[np.eye(3),UP*s*(wp(max(a,ENG))-wp(0))]
        if k in LEAN: q=TILT["pivot"]; T=T@np.vstack([turn((q[0],q[2]),-float(np.interp(a,TANG,TILT["deg"]))),[0,0,0,1]])      # turn() counts x towards z, the declaration the other way
        return T
    if g in("abody","arod"):
        e=turn((0,L.ANKLE_Z),a)@np.array([L.A_EYE[0],0,L.A_EYE[1],1]); d0=np.subtract(L.A_EYE,L.A_TRUN); d=np.array([e[0],e[2]])-L.A_TRUN; T=turn(L.A_TRUN,degrees(atan2(d[1],d[0])-atan2(d0[1],d0[0])))
        if g=="arod": u=d/np.hypot(*d); T=T.copy(); T[[0,2],3]+=u*(np.hypot(*d)-np.hypot(*d0))
        return T
S={}; bad=set()
def solid(i,M):
    k=P[i][0]
    if k not in S: S[k]=man(*mesh[k]); S[k] is None and bad.add(k)
    if S[k] is None: return None
    t=P[i][2]; q=S[k].transform(t); return q if M is None else q.transform(M)
def bends():
    """pieces that bend with the ankle, as their owners declare them ("motions" with "bends" in v2/out/*.json and order/*.json, the same place order/prove.py reads): kind -> {angle: solids in their bent shape, in leg coordinates}. They are judged at 0 as drawn and at those angles, not between"""
    B={}
    for m in L.MODULES:
        for f in(f"{R}/order/{m}.json",f"{R}/v2/out/{m}.json"):
            if not os.path.exists(f): continue
            for q in(json.load(open(f)).get("motions") or {}).values():
                if not(isinstance(q,dict) and q.get("bends") and q.get("joint")=="ankle"): continue
                sh=q.get("shapes") or {}
                if sh and not os.path.exists(R+"/"+sh["file"]): print("BENT SHAPES MISSING, not judged:",sh["file"]); sh={}
                Z=np.load(R+"/"+sh["file"]) if sh else None
                for k in q["kinds"]: B[m+"/"+k]={float(a):[man(v,Z[key+":f"]) for v in Z[key+":v"]] for a,key in(sh.get("at") or {}).items()}
    return B
BENT=bends(); NTH={}; [NTH.__setitem__(i,sum(1 for q in P[:i] if q[0]==p[0])) for i,p in enumerate(P) if p[0] in BENT]
rk=np.array([2 if p[1]=="foot" else 1 if p[1] in("abody","arod","spring") else 0 for p in P]); G=[p[1] for p in P]
def one(a):
    n=0; w={}
    M=[pose(p[1],a,p[4],p[0]) if r else None for p,r in zip(P,rk)]; C=[p[3] if m is None else p[3]@m[:,:3].T+m[:,3] for p,m in zip(P,M)]; lo=np.array([c.min(0) for c in C]); hi=np.array([c.max(0) for c in C]); Q={}
    out=set()
    for i in NTH:
        v=BENT[P[i][0]].get(float(a))
        if v: Q[i]=v[NTH[i]]; b=Q[i].bounding_box(); lo[i],hi[i]=b[:3],b[3:]
        elif a!=0: out.add(i)
    get=lambda i:Q[i] if i in Q else Q.setdefault(i,solid(i,M[i]))
    for i in np.where(rk>0)[0]:
        for j in np.where((lo<=hi[i]).all(1)&(hi>=lo[i]).all(1))[0]:
            if i in out or j in out: continue
            if rk[j]>rk[i] or (rk[j]==rk[i] and (True)): continue
            x,y=get(i),get(j)
            if x is None or y is None: continue
            n+=1; v=(x^y).volume()
            if v>.5: k=(P[i][0],P[j][0]); w[k]=w.get(k,0)+v
    return a,n,w,sorted(bad)
CART={"ankle/"+q for q in("spring_sleeve","spring_shoe","disc_up","disc_down","stop_washer","stop_bridge","spring_bolt","quiet_ring","spring_nut")}; OFF=("covers/","frame/bridge_screw_m5","battery/"); SERVICE="--service" in sys.argv; WAY=np.r_[0:12:1.,12:26:2.,26:37:1.5,38:98:4.]
_st={s["id"]:s for s in json.load(open(R+"/order/ankle.json"))["steps"]} if SERVICE else {}
def _rot(g,p):
    c,s_=cos(radians(g)),sin(radians(g)); return np.array([[c,0,s_,p[0]-c*p[0]-s_*p[2]],[0,1,0,0],[-s_,0,c,p[2]+s_*p[0]-c*p[2]],[0,0,0,1.]])
def way(d):
    """the way in of steps ankle.236 to 236c, backwards: d counts degrees of the first swing, then mm forwards, then degrees of the second, then mm straight out"""
    a,b,c=(_st["ankle.236"+k] for k in"abc"); da,l,dc=abs(a["deg"]),abs(b["by"][0]),abs(c["deg"]); q=[min(d,dc),min(max(d-dc,0),l),min(max(d-dc-l,0),da),max(d-dc-l-da,0)]; m=_rot(-q[0]*np.sign(c["deg"]),c["pivot"]); t=np.eye(4); t[0,3]=q[1]; u=np.eye(4); u[0,3]=q[3]; return u@_rot(-q[2]*np.sign(a["deg"]),a["pivot"])@t@m
def serve(d):
    """the way out of the spring: toes down 20 degrees, spring and bridge together along the way of the steps; covers and the four bridge screws are off"""
    a=-20.; n=0; w={}; I=[i for i,p in enumerate(P) if p[0] in CART]; J=[i for i,p in enumerate(P) if p[0] not in CART and ("--all" in sys.argv or not p[0].startswith(OFF))]; MP={i:pose(P[i][1],a,P[i][4],P[i][0]) if rk[i] else None for i in I+J}
    for i in I: m=np.eye(3,4) if MP[i] is None else MP[i].copy(); m=(way(d)@np.r_[m,[[0,0,0,1.]]])[:3]; m[2,3]-=.05 if d else 0; MP[i]=m
    C={i:P[i][3] if MP[i] is None else P[i][3]@MP[i][:,:3].T+MP[i][:,3] for i in I+J}; lo={i:c.min(0) for i,c in C.items()}; hi={i:c.max(0) for i,c in C.items()}
    for i in I:
        for j in J:
            if (lo[j]<=hi[i]).all() and (hi[j]>=lo[i]).all():
                x,y=solid(i,MP[i]),solid(j,MP[j])
                if x is None or y is None: continue
                n+=1; v=(x^y).volume()
                if v>.5: k=(P[i][0],P[j][0]); w[k]=w.get(k,0)+v
    return d,n,w,sorted(bad)
with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",3))) as pool: RES=pool.map(serve if SERVICE else one,WAY if SERVICE else A,chunksize=1)
worst={}; n=sum(q[1] for q in RES); bad={b for q in RES for b in q[3]}
for a,_,w,_ in RES:
    for k,v in w.items(): worst.setdefault(k,{})[a]=v
print(f"{len(P)} pieces, {len(A)} angles from {A[0]:+.0f} to {A[-1]:+.0f}, {n} pairs compared, {time.time()-t0:.0f} s; meshes not closed, not judged: {sorted(bad)}")
if SERVICE: worst={k:(w if 0. in w else {**w,0.:0.}) for k,w in worst.items()}; print("THE SPRING'S WAY OUT with the toes 20 degrees down: swing 12 degrees, 14 mm forwards, swing back 10.5 degrees, then straight out; read 'angle' below as degrees and mm of the way, one after the other; "+("the leg complete, so what is named here must come off first" if "--all" in sys.argv else "taken off before: "+", ".join(OFF)))
if BENT and not SERVICE: print("BEND, judged at 0 as drawn and in their owners' bent shapes at: "+"; ".join(f"{k} {sorted(v)}" for k,v in BENT.items()))
new={k:w for k,w in worst.items() if max(w.values())>w.get(0.,0)+.5}; soft=[k for k in new if any(s in q for q in k for s in SOFT)]
for name,K in(("BITES",[k for k in new if k not in soft]),("soft things in the way",soft)):
    print(name,len(K))
    for k in sorted(K,key=lambda k:-max(new[k].values()))[:45]: w=new[k]; m=max(w,key=w.get); print(f"  {w[m]:8.1f} mm3 at {m:+.0f}   {k[0]} | {k[1]}   at 0: {w.get(0.,0):.1f}, angles {min(w):+.0f}..{max(w):+.0f}")
json.dump(dict(angles=A.tolist(),pieces=len(P),pairs=n,open=sorted(bad),worst=[[*k,{str(a):round(v,2) for a,v in w.items()}] for k,w in new.items()]),open(sys.argv[sys.argv.index("-c")+1] if "-c" in sys.argv else R+"/analysis/leg2/ankle_sweep%s.json"%("_service" if SERVICE else ""),"w"),indent=0)
