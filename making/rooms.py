"""Do the drawn solids keep to the rooms agreed in v2/cable_room.py?   python making/rooms.py
Covers and loom read only the agreed numbers while they are drawn; here the numbers are compared with the packed meshes of both:
  loom     whatever of it stands beside the battery's top, where the covers' foam lies, must be inside a room
  covers   nothing of them may stand in a room
A mesh that is not closed gives no verdict and ends with 1, as a breach does."""
import os,sys,json
import numpy as np, manifold3d as m3
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.append(R+"/v2")
from cable_room import BESIDE_BATTERY as ROOMS, inside
X=(-13.,40.); Y=(30.,50.)      # where pads() in v2/covers.py lays its foam, on both sides
EPS=.02; box=lambda x,y,z:m3.Manifold.cube([b-a for a,b in(x,y,z)]).translate([x[0],y[0],z[0]])
def solid(V,F):
    for d in(4,3,2):
        U,k=np.unique(V.round(d),axis=0,return_inverse=True); f=k.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; q=m3.Mesh(U.astype("f4"),f.astype("u4")); q.merge(); m=m3.Manifold(q)
        if m.status()==m3.Error.NoError and abs(m.volume())>0: return m
def pieces(mod,lo,hi):
    Z=np.load(f"{R}/v2/mesh/{mod}.npz")
    for p in json.load(open(f"{R}/v2/out/{mod}.json"))["parts"]:
        i=p["id"]
        if i+":v" not in Z: yield i,None; continue
        V=Z[i+":v"]/(1000. if Z[i+":v"].dtype.kind=="i" else 1.)
        for n,t in enumerate(np.array(p["T"]).reshape(-1,3,4)):
            W=V@t[:,:3].T+t[:,3]
            if (W.min(0)<hi).all() and (W.max(0)>lo).all(): yield f"{i}[{n}]",solid(W,Z[i+":f"].astype(int))
bad=[]; z=(min(r[2][0] for r in ROOMS.values()),max(r[2][1] for r in ROOMS.values())); n=0
for s in(1,-1):
    y=Y if s>0 else (-Y[1],-Y[0])
    for i,m in pieces("loom",(X[0],y[0],z[0]),(X[1],y[1],z[1])):
        if m is None: bad.append(f"no verdict: loom/{i} is not closed or has no mesh"); continue
        for q in (m^box(X,y,z)).decompose():
            if q.volume()<1e-3: continue
            b=np.array(q.bounding_box()); n+=1
            if not inside(b[:3]+EPS,b[3:]-EPS): bad.append(f"loom/{i} stands outside the rooms: x {b[0]:.1f} to {b[3]:.1f}, y {b[1]:.1f} to {b[4]:.1f}, z {b[2]:.1f} to {b[5]:.1f}")
for r,(x,y,zz) in ROOMS.items():
    for i,m in pieces("covers",(x[0],y[0],zz[0]),(x[1],y[1],zz[1])):
        if m is None: bad.append(f"no verdict: covers/{i} is not closed or has no mesh"); continue
        n+=1; v=(m^box(*[(a+EPS,b-EPS) for a,b in(x,y,zz)])).volume()
        if v>.01: bad.append(f"covers/{i} stands in the room {r}: {v:.2f} mm3")
[print("WRONG",q) for q in dict.fromkeys(bad)]; print(f"{n} pieces near {len(ROOMS)} rooms, {len(set(bad))} wrong" if n else "NOTHING was near the rooms: no verdict"); sys.exit(bool(bad) or not n)
