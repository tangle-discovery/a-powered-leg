"""python analysis/leg2/aircheck.py     what stands in the air's way round the ankle motor's can, a few seconds.
Keep clear: a ring 8 mm deep (radius 27.5 to 35.5) round the drive's axis, stations -42 to -14, in leg coordinates; it turns with the drive, so it is tried at rest, 2.98 degrees forward (toes 20 up) and .77 back.
The can's own plugs are named but not refused. Writes aircheck.json with the solid's place, and v2/mesh/keep-ankle-air.npz (v, f; mm, leg coordinates, drive at rest)."""
import sys,os,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import swing as S; from swing import *; import numpy as np, manifold3d as m3
S0,S1,R0,R1=-42.,-14.,27.5,35.5; d=np.array([L.A_DIR[0],0,L.A_DIR[1]]); o=np.array([L.A_TRUN[0],0,L.A_TRUN[1]]); y=np.array([0,1.,0]); x=np.cross(y,d); T=np.c_[x,y,d,o+S0*d]
if np.linalg.det(T[:,:3])<0: T[:,0]*=-1
ring=(m3.Manifold.cylinder(S1-S0,R1,R1,180)-m3.Manifold.cylinder(S1-S0+2,R0+.02,R0+.02,180).translate((0,0,-1))).transform(T); q=ring.to_mesh(); V=np.array(q.vert_properties)[:,:3]
if __name__=="__main__":
    np.savez_compressed(S.R+"/v2/mesh/keep-ankle-air.npz",v=V.astype("f4"),f=np.array(q.tri_verts).astype("u4")); S.load("frame knee ankle kdrive adrive spring battery boards loom covers".split()); out={}
    for a in(0,20,-15):
        A=pose("ankle",a)[0]; M=A["abody"]; k=ring.transform(M); W=V@M[:,:3].T+M[:,3]; lo,hi=W.min(0),W.max(0)
        for p in P:
            t=mul(A[p[3]],p[2]) if p[3] in A else p[2]; w=G[p[0]][0]@t[:,:3].T+t[:,3]
            if (w.max(0)<lo).any() or (w.min(0)>hi).any(): continue
            m=man_of(p[0])
            if m is None: continue
            c=k^m.transform(t); v=c.volume()
            if v>.05: b=c.bounding_box(); out.setdefault("/".join(p[0]),{})[str(a)]=[round(v,1)]+[round(e) for e in b]
    J=dict(ring=dict(from_leg_xyz=[round(e,1) for e in o+S0*d],to_leg_xyz=[round(e,1) for e in o+S1*d],radius=[R0,R1]),box_leg=dict(min=[round(float(e),1) for e in V.min(0)],max=[round(float(e),1) for e in V.max(0)]),inside_mm3=out)
    json.dump(J,open(H+"/aircheck.json","w"),indent=1); print(J["ring"],J["box_leg"]); print("ring",round(ring.volume()),"mm3")
    for n,r in sorted(out.items(),key=lambda e:-max(x[0] for x in e[1].values())): print(f"  {n:34s}",{a:x[0] for a,x in r.items()},"at",next(iter(r.values()))[1:],"(own plug)" if n[:6]=="adrive" else "")
