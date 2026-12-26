"""Shared by the recount: reads the drawn solids and the records of one state of the leg. Knows nothing of our own sums.
A state is a folder that holds v2/out, v2/mesh and order as they stand in one commit. Default: this repository as it lies there."""
import os,json,glob,sys
import numpy as np
REPO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ROOT=sys.argv[1] if len(sys.argv)>1 and os.path.isdir(sys.argv[1]) else REPO
G=9.81
def out(m): return json.load(open(f"{ROOT}/v2/out/{m}.json"))
def modules(): return sorted(os.path.basename(p)[:-5] for p in glob.glob(f"{ROOT}/v2/out/*.json"))
_Z={}
def mesh(m,i):
    """corners (mm) and triangles of one kind, in its own coordinates"""
    if m not in _Z: _Z[m]=np.load(f"{ROOT}/v2/mesh/{m}.npz")
    Z=_Z[m]; return Z[i+":v"].reshape(-1,3).astype(float)/1000,Z[i+":f"].reshape(-1,3).astype(int)
def volume(v,f):
    """mm3 inside a closed skin of triangles (sum of signed tetrahedra)"""
    a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]]; return float(np.einsum('ij,ij->i',a,np.cross(b,c)).sum()/6)
def area(v,f): a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]]; return float(np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2)
def place(v,T): T=np.array(T,float).reshape(3,4); return v@T[:,:3].T+T[:,3]
def part(m,i): return next(q for q in out(m)["parts"] if q["id"]==i)
def world(m,i,n=0):
    """one piece in the leg's coordinates: x forward, y left, z up"""
    q=part(m,i); v,f=mesh(m,i); return place(v,q["T"][n]),f
def record(m):
    d=json.load(open(f"{ROOT}/order/{m}.json"))["kinds"]; return {k["id"]:k for k in (d if isinstance(d,list) else [dict(b,id=a) for a,b in d.items()])}
def state(): p=ROOT+"/COMMIT"; return open(p).read().strip() if os.path.exists(p) else "here"
def save(n,d):
    """the result of one number, in a folder named after the commit whose solids were read"""
    p=os.path.join(os.path.dirname(os.path.abspath(__file__)),"rehearsal",state()); os.makedirs(p,exist_ok=True); json.dump(dict(solids_of=state(),**d),open(f"{p}/{n}.json","w"),indent=1); print(json.dumps(d,indent=1))
def section(parts,z,axis=2):
    """cut placed pieces [(section, kind, number)] by a plane across AXIS (2: height; 0: forward) at Z. Area mm2, its middle, second moments about it (first: of the second coordinate, second: of the first), and the points of the cut. Coordinates in the cut: x,y or, across x, z,y"""
    A=Sx=Sy=Ixx=Iyy=Ixy=0; pts=[]
    for m,i,k in parts:
        v,f=world(m,i,k); v=v if axis==2 else v[:,[2,1,0]]*[1,1,1]; t=v[f]; d=t[:,:,2]-z; s=(d>0); c=s.sum(1); sel=(c==1)|(c==2); t=t[sel]; d=d[sel]; s=s[sel]
        nrm=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])
        segs=[]
        for a,b in((0,1),(1,2),(2,0)):
            cr=s[:,a]!=s[:,b]; w=np.where(cr,d[:,a]/np.where(cr,d[:,a]-d[:,b],1),np.nan); segs.append(t[:,a]+(t[:,b]-t[:,a])*w[:,None])
        P=np.stack(segs,1)[:,:,:2]; ok=~np.isnan(P[:,:,0]); p=np.array([q[o] for q,o in zip(P,ok)])
        e=p[:,1]-p[:,0]; flip=(e[:,0]*nrm[:,1]-e[:,1]*nrm[:,0])>0; # outward normal should be to the right of ccw edge: (ey,-ex)
        out_=(e[:,1]*nrm[:,0]-e[:,0]*nrm[:,1]); p[out_<0]=p[out_<0][:,::-1]
        x0,y0,x1,y1=p[:,0,0],p[:,0,1],p[:,1,0],p[:,1,1]; cz=x0*y1-x1*y0
        A+=cz.sum()/2; Sx+=((x0+x1)*cz).sum()/6; Sy+=((y0+y1)*cz).sum()/6; Ixx+=((y0*y0+y0*y1+y1*y1)*cz).sum()/12; Iyy+=((x0*x0+x0*x1+x1*x1)*cz).sum()/12; Ixy+=((x0*y1+2*x0*y0+2*x1*y1+x1*y0)*cz).sum()/24; pts.append(p.reshape(-1,2))
    P=np.concatenate(pts) if pts else np.zeros((0,2)); 
    return A,Sx/A,Sy/A,Ixx-Sy*Sy/A,Iyy-Sx*Sx/A,Ixy-Sx*Sy/A,P
