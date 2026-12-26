"""What the other scripts in this folder read of the leg in v2: solids, their places, weights and the geometry of the two drives. Nothing here is typed in from a drawing.
  parts()      every kind of every module: list (v2/out/*.json), volume, centre and second moments (v2/mesh/*.npz), record (order/*.json)
  geometry()   axes, cranks, trunnions, lead, travel: measured on the solids and compared with v2/layout.py"""
import os,sys,json,glob,functools,hashlib
for _k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(_k,"1")      # small sums on a crowded box: many threads only wait for each other
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0,os.path.join(ROOT,"v2")); sys.dont_write_bytecode=True
import layout as L
sys.path.remove(os.path.join(ROOT,"v2"))      # v2 has a socket.py that would stand in front of the standard one
MODULES=L.MODULES
V2=os.environ.get("LEG_SOLIDS") or ROOT+"/v2"        # run.py points this at a frozen copy, so that every script of one run sees the same leg while owners go on building
def solid(V,F):
    """volume [mm3], centre [mm] and second moments about the origin [mm5] of a closed mesh"""
    c0=V.mean(0); a,b,c=((V[F[:,i]]-c0) for i in range(3)); d=np.einsum("ij,ij->i",a,np.cross(b,c)); s=a+b+c; vol=d.sum()/6
    if abs(vol)<1e-9: return 0.,c0,np.zeros((3,3))
    m=(d[:,None]*s).sum(0)/24; S=sum(np.einsum("i,ij,ik->jk",d,q,q) for q in(a,b,c,s))/120; cen=m/vol; S=S-vol*np.outer(cen,cen); cen=cen+c0            # S now about the centre
    return float(vol),cen,S
def load(m):
    out=json.load(open(f"{V2}/out/{m}.json"))["parts"]; f=f"{V2}/mesh/{m}.npz"; Z=np.load(f) if os.path.exists(f) else None
    r=f"{ROOT}/order/{m}.json"; K=json.load(open(r)).get("kinds",{}) if os.path.exists(r) else {}
    return out,Z,K
def verts(m,i,world=True):
    """points of every piece of one kind, in leg coordinates"""
    out,Z,_=_mod(m); p=next(q for q in out if q["id"]==i); V=Z[i+":v"].astype(float); V=V/1000 if Z[i+":v"].dtype.kind=="i" else V; T=np.array(p["T"]).reshape(-1,3,4); return [V@t[:,:3].T+t[:,3] for t in T] if world else V
@functools.lru_cache(None)
def _mod(m): return load(m)
@functools.lru_cache(None)
def parts():
    P=[]
    for m in MODULES:
        out,Z,K=_mod(m); names=set(Z.files) if Z is not None else set()
        for p in out:
            q=dict(module=m,id=p["id"],name=p["name"],mat=p["mat"],group=p["group"],n=len(p["T"]),vol=float(p["vol_mm3"]),T=np.array(p["T"]).reshape(-1,3,4),printed=(K.get(p["id"]) or {}).get("mass_g"),note="mesh")
            if p["id"]+":v" in names:
                V=Z[p["id"]+":v"].astype(float); V=V/1000 if Z[p["id"]+":v"].dtype.kind=="i" else V; v,c,S=solid(V,Z[p["id"]+":f"].astype(int)); q["vol_mesh"]=v; ok=v>0 and abs(v-q["vol"])<=.05*q["vol"]+.05
                if not ok: lo,hi=V.min(0),V.max(0); c=(lo+hi)/2; S=np.diag((hi-lo)**2/12)*q["vol"]; q["note"]="mesh volume differs: box used for centre and inertia"
                else: S=S*q["vol"]/v
            else: c,S=np.zeros(3),np.zeros((3,3)); q.update(note="no mesh: centre taken at its place",vol_mesh=None)
            q.update(c=c,S=S); P.append(q)
    return P
def fingerprint():
    """changes when a list, a mesh or a record changes"""
    h=hashlib.md5()
    for f in sorted(glob.glob(V2+"/out/*.json")+glob.glob(V2+"/mesh/*.npz")+[p for p in glob.glob(ROOT+"/order/*.json") if os.path.basename(p)[:-5] in MODULES]+[ROOT+"/v2/layout.py"]): h.update(open(f,"rb").read())
    return h.hexdigest()[:12]
def one(m,id,name):
    """the kind of module m with this id; if the owner renamed it, the one whose name fits"""
    import re
    for f in(lambda p:p["id"]==id,lambda p:re.search(name,p["name"])):
        r=[p for p in parts() if p["module"]==m and f(p)]
        if r: return r[0]
    raise KeyError(f"{m}: nothing called {id} or {name}; the owner renamed it, change analysis/leg2/leg.py")
def centre(p,i=0): return p["T"][i][:,:3]@p["c"]+p["T"][i][:,3]
def helix_lead(m,rod):
    """lead [mm], pitch circle [mm], number of balls: from where the balls of the nut stand, turning about the drive's line. rod: (point, direction)"""
    b=one(m,"ball","^Ball d"); X=np.array([centre(b,i) for i in range(b["n"])]); o,d=rod; y=np.array([0,1.,0]); e=np.cross(y,d); R=X-o; s=R@d; a=np.unwrap(np.arctan2(R@y,R@e)); r=np.hypot(R@y,R@e)
    k=np.argsort(s); best=None
    for l in np.arange(2,10.01,.05):
        for sg in(1,-1):
            z=np.exp(1j*(np.arctan2(R@y,R@e)-sg*2*np.pi*s/l)); q=abs(z.mean()); best=(q,l,sg) if best is None or q>best[0]+1e-9 else best
    return dict(lead_mm=round(float(best[1]),2),fit=float(best[0]),pitch_circle_mm=float(2*r.mean()),balls=int(b["n"]))
@functools.lru_cache(None)
def geometry():
    """all lengths mm, angles deg; x forward, z up. 'drawn' values come from the solids"""
    P=parts(); o={}
    def axis(p):                                        # middle of the round thing seen along y: a keyway or an oil hole does not move it
        V=np.concatenate(verts(p["module"],p["id"])); return ((V.min(0)+V.max(0))/2)[[0,2]]
    kn=axis(one("knee","shaft",r"[Ss]haft")); an=axis(one("ankle","shaft",r"[Ss]haft"))
    kt=axis(one("kdrive","trunnion_sleeve",r"[Tt]runnion")); at=axis(one("adrive","trunnion_pin",r"[Tt]runnion"))
    ke=axis(one("kdrive","eye_bush",r"[Ee]ye bush")); ae=axis(one("spring","ball",r"[Ss]pherical bearing, ball"))
    for j,ax,tr,ey,Lk,Lt,Le,mod in(("knee",kn,kt,ke,(0,L.KNEE_Z),L.K_TRUN,L.K_EYE,"kdrive"),("ankle",an,at,ae,(0,L.ANKLE_Z),L.A_TRUN,L.A_EYE,"adrive")):
        e=ey-ax; d=(ey-tr)/np.hypot(*(ey-tr)); u=np.array([d[0],0,d[1]]); h=helix_lead(mod,(np.array([tr[0],0,tr[1]]),u))
        o[j]=dict(axis=[float(q) for q in ax],trunnion=[float(q) for q in tr],eye=[float(q) for q in ey],crank_mm=float(np.hypot(*e)),crank_dir_deg=float(np.degrees(np.arctan2(e[1],e[0]))%360),length_mm=float(np.hypot(*(ey-tr))),
            off_layout_mm=float(max(np.hypot(*(ax-np.array(Lk))),np.hypot(*(tr-np.array(Lt))),np.hypot(*(ey-np.array(Le))))),**h)
        o[j]["lead_layout_mm"]=(L.KD if j=="knee" else L.AD)["lead"]
    o["knee"]["range_deg"]=[0.,float(L.KNEE["flex_max"])]; o["ankle"]["range_deg"]=[-float(L.ANKLE["pf"]),float(L.ANKLE["df"])]
    return o
def arm(j,deg):
    """length of the drive [mm] and its lever arm [mm] at the joint angle. knee: flexion positive; ankle: toes up positive"""
    g=geometry()[j]; a=np.radians(g["crank_dir_deg"]+np.asarray(deg,float)); r=g["crank_mm"]; ax=np.array(g["axis"]); tr=np.array(g["trunnion"]); x=ax[0]+r*np.cos(a)-tr[0]; z=ax[1]+r*np.sin(a)-tr[1]; l=np.hypot(x,z); return l,np.abs(r*np.cos(a)*z-r*np.sin(a)*x)/l
if __name__=="__main__":
    g=geometry(); print(json.dumps(g,indent=1)); print("prints of the solids",fingerprint())
    for j,A in(("knee",range(0,121,20)),("ankle",range(-20,21,10))): print(j,[(a,round(float(arm(j,a)[0]),1),round(float(arm(j,a)[1]),1)) for a in A])
