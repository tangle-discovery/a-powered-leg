"""python analysis/leg2/frame_hand.py Z X     hand sum of the side frame's stress at height Z, distance X: push, fore-aft bending and twist; without the sideways bending from the ledge"""
import sys,numpy as np,shapely.geometry as sg; from math import *
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import frame as F
Fr=F.Mod('frame'); q=Fr.solid('frame_left'); Z=float(sys.argv[1]) if len(sys.argv)>1 else 177.; X0=float(sys.argv[2]) if len(sys.argv)>2 else 2.4
def sec(q,z):
    o=sg.Polygon()
    for r in q.slice(z).to_polygons():
        if len(r)>2: o=o.symmetric_difference(sg.Polygon(r).buffer(0))
    return o
def prop(p):
    a=0;sx=sy=ixx=iyy=ixy=0
    for g in(p.geoms if hasattr(p,'geoms') else [p]):
        for ring,s in [(g.exterior,1)]+[(i,-1) for i in g.interiors]:
            c=np.array(sg.polygon.orient(sg.Polygon(ring)).exterior.coords); x,y=c[:-1].T; X,Y=c[1:].T; k=x*Y-X*y
            a+=s*k.sum()/2; sx+=s*((x+X)*k).sum()/6; sy+=s*((y+Y)*k).sum()/6; ixx+=s*((x*x+x*X+X*X)*k).sum()/12; iyy+=s*((y*y+y*Y+Y*Y)*k).sum()/12; ixy+=s*((x*Y+2*x*y+2*X*Y+X*y)*k).sum()/24
    cx,cy=sx/a,sy/a; return a,cx,cy,ixx-a*cx*cx,iyy-a*cy*cy,ixy-a*cx*cy
p=sec(q,Z); A,cx,cy,Ix,Iy,Ixy=prop(p); b=p.bounds
print(f"z {Z}: strip {A:.0f} mm2, centre ({cx:.1f},{cy:.1f}), I fore-aft {Ix:.0f}, I sideways {Iy:.0f} mm4, x {b[0]:.1f}..{b[2]:.1f} y {b[1]:.1f}..{b[3]:.1f}")
C=F.cases()
for n in("ISO II once, 4025 N","twist 50 Nm","dead motor, 26.8 kN on the front stop, once","stumble, 210 Nm bends the knee at 32 deg","ISO I once, 4480 N","push-off with helper spring, each step"):
    f=np.zeros(3); m=np.zeros(3); c=np.array([cx,0,Z]); by={1:np.zeros(3),-1:np.zeros(3)}
    for (w,s),v in F.wrench(C[n]):
        P=np.array(F.POINT(w,s),float)
        if P[2]<Z: f+=v; m+=np.cross(P-c,v)
    # force the upper part feels at the cut from below: f; moments about the box's middle: m
    N=f[2]; Mside=m[0]; Mfa=m[1]; T=m[2]
    x=X0-cx; box=N/(2*A)+0.; 
    sfa=abs(Mfa)/2*abs(x)/Ix; sN=abs(N)/2/A; sside=abs(Mside)/(2*cy)/A; 
    # torsion as two strips: a pair of forces T/(2 cy) each fore-aft at the strips, bending them between the ties at the ledge (z 168) and the ring (z 284) like a beam held at both ends
    H=T/(2*cy); la=abs(Z-(168+284)/2); Mt=abs(H)*la; st=Mt*abs(x)/Ix; Vx=f[0]/2
    t=6.; Am=2*cy*(b[2]-b[0]+8); tau=abs(T)/(2*Am*2.5)
    print(f"{n[:22]}: N {N:.0f} N, fore-aft {Mfa/1000:.0f} Nm, sideways {Mside/1000:.0f} Nm, twist {T/1000:.1f} Nm")
    print(f"    push {sN:.0f} + fore-aft {sfa:.0f} + sideways as a pair {sside:.0f} = {sN+sfa+sside:.0f} MPa as a box; twist as two strips +{st:.0f} -> {sN+sfa+sside+st:.0f}; twist in a closed box 2.5 thick: shear {tau:.0f} MPa")
