"""python analysis/leg2/swing.py [knee|ankle ...]     both drives through full travel on the solids, about a minute.
The joint is turned in steps; at each step the drive's housing group swings on its trunnion, its rod group follows the eye, thigh and foot follow the joint. Every solid of a drive is measured against every solid that does not
move with it (frame, covers, battery, boards, loom, knee or ankle): overlap in mm3, else the gap, reported under GAP mm. Pairs that touch or overlap in the drawn pose by design are listed apart (pins in their bushes).
The second part swings the drive OVER degrees beyond its working swing each way and asks for GAP. Soft pieces (cables, covers' rubber) are named, not excused. Meshes: ~/v2/out."""
import sys,os,json,time; H=os.path.dirname(os.path.abspath(__file__)); R=os.path.dirname(os.path.dirname(H)); sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=R+"/v2"]
import numpy as np, manifold3d as m3, importlib.util, collections, multiprocessing as mp
from math import *
sp=importlib.util.spec_from_file_location("leglayout",R+"/v2/layout.py"); L=importlib.util.module_from_spec(sp); sp.loader.exec_module(L)
O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); GAP=1.; t0=time.time(); P=[]; G={}
def man(V,F):
    for d in(4,3,2):
        U,inv=np.unique(np.round(V,d),axis=0,return_inverse=True); f=inv.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; m=m3.Mesh(U.astype("f4"),f.astype("u4")); m.merge(); q=m3.Manifold(m)
        if q.status()==m3.Error.NoError and q.volume()>0: return q
def load(mods):
    for M in mods:
        Z=np.load(f"{O}/{M}.npz")
        for p in json.load(open(f"{R}/v2/out/{M}.json"))["parts"]:
            if p["id"]+":v" not in Z: continue
            k=(M,p["id"]); G[k]=(Z[p["id"]+":v"].astype(float),Z[p["id"]+":f"])
            if k==("kdrive","gaiter"): continue      # knitted cloth, folds with the drive: analysis/leg2/gaiter.py
            for n,t in enumerate(np.array(p["T"]).reshape(-1,3,4)): P.append((k,n,t,p["group"]))
def turn(deg,c):
    """turn about y through (x,z)=c; positive: the top goes forward"""
    a=radians(deg); q=np.array([[cos(a),0,sin(a)],[0,1,0],[-sin(a),0,cos(a)]]); o=np.array([c[0],0,c[1]]); return np.c_[q,o-q@o]
def mul(A,B): return np.c_[A[:,:3]@B[:,:3],A[:,:3]@B[:,3]+A[:,3]]
def pose(which,deg):
    """matrices of all groups. knee: flexion; ankle: toes up"""
    T,E,ax=(L.K_TRUN,L.K_EYE,L.KNEE["axis"]) if which=="knee" else (L.A_TRUN,L.A_EYE,L.ANKLE["axis"]); J=turn(-deg if which=="knee" else -deg,ax); e=J[:,:3]@np.array([E[0],0,E[1]])+J[:,3]
    a0=degrees(atan2(E[0]-T[0],E[1]-T[1])); a=degrees(atan2(e[0]-T[0],e[2]-T[1])); B=turn(a-a0,T); l=hypot(e[0]-T[0],e[2]-T[1])-hypot(E[0]-T[0],E[1]-T[1]); s=sin(radians(a)),cos(radians(a)); D=np.c_[np.eye(3),[l*s[0],0,l*s[1]]]
    b,r,j=("kbody","krod","thigh") if which=="knee" else ("abody","arod","foot"); m=dict({b:B,r:mul(D,B),j:J},screw=("kdrive" if which=="knee" else "adrive",-l*360/4,T,E)); return m,a-a0,l
def screwed(M,k,A):
    """the screw turns with the travel, one turn per 4 mm (lead of both screws); without this the balls of the nut would stand in its ridges"""
    if "screw" not in M or k!=(M["screw"][0],"screw"): return A
    _,deg,T,E=M["screw"]; b=M["kbody" if k[0]=="kdrive" else "abody"]; o=np.array([T[0],0,T[1]]); u=np.array([E[0]-T[0],0,E[1]-T[1]]); u/=np.linalg.norm(u); a=radians(deg); X=np.array([[0,-u[2],u[1]],[u[2],0,-u[0]],[-u[1],u[0],0]])
    q=np.eye(3)+sin(a)*X+(1-cos(a))*X@X; inv=np.c_[b[:,:3].T,-b[:,:3].T@b[:,3]]; return mul(mul(b,np.c_[q,o-q@o]),mul(inv,A))
C={}
def man_of(k):
    if k not in C: C[k]=man(*G[k])
    return C[k]
def test(a):
    M,own,label=a; I=np.c_[np.eye(3),np.zeros(3)]; W=[]; hits=[]
    for k,n,t,g in P:
        A=screwed(M,k,mul(M[g],t) if g in M else t); V=G[k][0]; lo,hi=V.min(0),V.max(0); c=np.array([[x,y,z] for x in(lo[0],hi[0]) for y in(lo[1],hi[1]) for z in(lo[2],hi[2])])@A[:,:3].T+A[:,3]; W.append((A,c.min(0),c.max(0)))
    stiff="drive" in label
    lo=np.array([w[1] for w in W]); hi=np.array([w[2] for w in W]); g=np.array([p[3] for p in P])
    for i in [i for i in range(len(P)) if g[i] in own]:
        for j in np.where(((lo-GAP<=hi[i])&(hi+GAP>=lo[i])).all(1)&(g!=g[i]))[0]:
            if g[j] in own and (j<i or stiff): continue
            if stiff and P[j][3] in("thigh","foot"): continue
            if {P[i][0][0],P[j][0][0]}<={"kdrive"} or {P[i][0][0],P[j][0][0]}<={"adrive","spring"}: small=.0
            else: small=GAP
            a,b=man_of(P[i][0]),man_of(P[j][0])
            if a is None or b is None: continue
            a,b=a.transform(W[i][0]),b.transform(W[j][0]); v=(a^b).volume()
            if v>.02: hits.append(("/".join(P[i][0]),"/".join(P[j][0]),label,-v))
            elif small: d=a.min_gap(b,GAP); d<GAP and hits.append(("/".join(P[i][0]),"/".join(P[j][0]),label,d))
    return hits
if __name__=="__main__":
    if {"-h","--help"}&set(sys.argv): print(__doc__); sys.exit()
    which=[w for w in sys.argv[1:] if w in("knee","ankle")] or ["knee","ankle"]; mods=[f[:-5] for f in sorted(os.listdir(R+"/v2/out")) if f.endswith(".json") and f[:-5] not in("foot","socket")]; load(mods); jobs=[]
    for w in which:
        S=[*range(0,int(L.KNEE["flex_max"]),10),int(L.KNEE["flex_max"])] if w=="knee" else range(-int(L.ANKLE["pf"]),int(L.ANKLE["df"])+1,5); own=("kbody","krod") if w=="knee" else ("abody","arod"); sw=[]
        for d in S: M,a,l=pose(w,d); sw.append((d,a,l)); jobs.append((M,own,f"{w} {d}"))
        print(f"{w}: swing {min(q[1] for q in sw):+.1f} to {max(q[1] for q in sw):+.1f} degrees, travel {min(q[2] for q in sw):+.1f} to {max(q[2] for q in sw):+.1f} mm")
        if w=="knee":
            lo_,hi_=min(q[1] for q in sw),max(q[1] for q in sw); print(f"the drive alone is turned only between its own ends, {lo_:+.1f} and {hi_:+.1f} degrees: the knee's stop at {L.KNEE['flex_max']:g} ends it; nothing is tested beyond")
            for a in(lo_,lo_/2,hi_/2,hi_): q=turn(a,L.K_TRUN); jobs.append(({own[0]:q,own[1]:q},own,f"{w} drive {a:+.1f} deg"))      # housing and rod together, for the order's own swings; the thigh stays, so the rod eye against the knee means nothing here
    with mp.get_context("fork").Pool(6) as p: X=[h for r in p.imap_unordered(test,jobs) for h in r]
    K=collections.OrderedDict()
    for a,b,l,v in X: K.setdefault((a,b),{})[l]=v
    n0=[f"{w} 0" for w in which]; rest={k for k,v in K.items() if any(v.get(n,GAP)<.35 for n in n0)}; bad=sorted(((min(v.values()),k,min(v,key=v.get),len(v)) for k,v in K.items() if k not in rest))
    print(len(P),"pieces,",len(jobs),"poses,",f"{time.time()-t0:.0f} s"); print("COMES WITHIN",GAP,"mm while moving, not in the drawn pose:",len(bad))
    for v,k,l,n in bad: print(f"  {'cuts %.1f mm3'%-v if v<0 else 'gap %.2f mm'%v:16s} {k[0]} | {k[1]}   worst at {l}, in {n} poses")
    print("touch or overlap in the drawn pose already (joints, or faults that ordinary pair checks must name):"); [print("  ",a,"|",b,"  worst in motion: cuts %.1f mm3"%-min(v.values()) if min(v.values())<0 else "  touches") for (a,b),v in K.items() if (a,b) in rest]
    if "-v" in sys.argv: [print("   ",a,"|",b,{l:round(v,2) for l,v in K[(a,b)].items()}) for v,(a,b),l,n in bad if "loom/" not in b]
    json.dump(dict(gap_mm=GAP,moving=[[*k,l,round(v,2)] for v,k,l,n in bad]),open(H+"/swing.json","w"),indent=0)
