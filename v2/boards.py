"""BOARDS: the two motor drives, the main computer board, the knee sensor and power board, the pack's socket, and the tray that carries them.
Each motor has a moteus n1 drive (mjbots); its board is drawn from its own published layout, v2/n1/layout.json, origin and licence beside it. Main board and knee node are ours: every part stands in the netlist v2/circuits/main.json and node.json, its place comes from v2/place.py, its tracks from v2/track.py. The circuits are not simulated, the tracks not checked by a board maker's program. Nothing built or tested.
Board frame: u = leg y, v = leg z, w = leg x (out of the front face). This file also writes v2/ports-boards.json: sockets for the loom, holes for the frame.
Thousands of tiny parts: the solids here are made with manifold3d (closed by construction, quick) instead of the CAD kernel; Kit gets the finished meshes."""
import kit,manifold3d as m3,numpy as np,random,layout as L
from skinfix import CAN_SCREWS
from math import *
R=random.Random(7)
# ================================================================ a light solid modeller
class T:
    def __init__(s,m): s.m=m
    def __mul__(s,o):
        if isinstance(o,T): return T(s.m@o.m)
        if isinstance(o,S): return S(o.m.transform(s.m[:3]))
        return [s*q for q in o]
class S:
    def __init__(s,m): s.m=m
    def __add__(s,o): return S(m3.Manifold.batch_boolean([s.m]+[q.m for q in (o if isinstance(o,list) else [o])],m3.OpType.Add))
    def __sub__(s,o): return S(m3.Manifold.batch_boolean([s.m]+[q.m for q in (o if isinstance(o,list) else [o])],m3.OpType.Subtract))
    def __and__(s,o): return S(s.m^o.m)
def Pos(x=0,y=0,z=0): m=np.eye(4); m[:3,3]=(x,y,z); return T(m)
def Rot(a=0,b=0,c=0):
    a,b,c=map(radians,(a,b,c)); X=np.array([[1,0,0],[0,cos(a),-sin(a)],[0,sin(a),cos(a)]]); Y=np.array([[cos(b),0,sin(b)],[0,1,0],[-sin(b),0,cos(b)]]); Z=np.array([[cos(c),-sin(c),0],[sin(c),cos(c),0],[0,0,1]]); m=np.eye(4); m[:3,:3]=X@Y@Z; return T(m)
def frame(o,xd,zd): x,z=np.array(xd,float),np.array(zd,float); z/=np.linalg.norm(z); x-=z*(x@z); x/=np.linalg.norm(x); m=np.eye(4); m[:3,0],m[:3,1],m[:3,2],m[:3,3]=x,np.cross(z,x),z,o; return T(m)
def X(x,y,z): return frame((x,y,z),(0,1,0),(1,0,0))         # +Z forwards, +X to the left
def Y(x,y,z,s=1): return frame((x,y,z),(1,0,0),(0,s,0))      # +Z sideways
def segs(r): return int(max(10,min(72,14*sqrt(r)+4)))//2*2
def ccw(p): p=np.array(p,float); q=np.roll(p,-1,0); return p if (p[:,0]*q[:,1]-q[:,0]*p[:,1]).sum()>0 else p[::-1]
def flat(pts,h): return S(m3.CrossSection([ccw(pts)]).extrude(h))
def Box(x,y,z): return S(m3.Manifold.cube((x,y,z),True))
def cyl(r,h,z=0): return S(m3.Manifold.cylinder(h,r,r,segs(r)).translate((0,0,z)))
def cone(r0,r1,h,z=0): return S(m3.Manifold.cylinder(h,r0,r1,segs(max(r0,r1))).translate((0,0,z)))
def Cylinder(r,h): return cyl(r,h,-h/2)
def tube(ro,ri,h,z=0): return cyl(ro,h,z)-cyl(ri,h+2,z-1)
def turned(pts,n=0): return S(m3.CrossSection([ccw(pts)]).revolve(n or segs(max(p[0] for p in pts))))
def hexa(af,h,z=0): return S(m3.Manifold.cylinder(h,af/sqrt(3),af/sqrt(3),6).translate((0,0,z)))
def rr(x,y,r,n=4):
    if r<=0: return [(-x/2,-y/2),(x/2,-y/2),(x/2,y/2),(-x/2,y/2)]
    r=min(r,min(x,y)/2-.001); return [(sx*(x/2-r)+r*cos(a0+pi/2*i/n),sy*(y/2-r)+r*sin(a0+pi/2*i/n)) for sx,sy,a0 in((1,1,0),(-1,1,pi/2),(-1,-1,pi),(1,-1,1.5*pi)) for i in range(n+1)]
def box(x,y,z,r=0,at=(0,0,0),c=0,cb=0):
    """centred in x,y, standing on z=0; upright edges rounded r, top edge broken by c, bottom edge by cb"""
    if not(c or cb): return Pos(*at)*flat(rr(x,y,r),z)
    P=[]
    for h,k in((0,cb),(cb,0),(z-c,0),(z,c)): P+=[(a,b,h) for a,b in rr(x-2*k,y-2*k,max(r-k*.6,0))]
    return Pos(*at)*S(m3.Manifold.hull_points(np.array(P)))
def bx(x0,x1,y0,y1,z0,z1,c=0): x0,x1=sorted((x0,x1)); y0,y1=sorted((y0,y1)); return Pos((x0+x1)/2,(y0+y1)/2,(z0+z1)/2)*Box(x1-x0,y1-y0,z1-z0) if not c else box(x1-x0,y1-y0,z1-z0,0,((x0+x1)/2,(y0+y1)/2,z0),c,c)
def group(items): return S(m3.Manifold.batch_boolean([q.m for q in items],m3.OpType.Add))
def moved(sh,q): return q*sh
def many(sh,pl): return group([q*sh for q in pl])
def prof(pts,w,axis="x"):
    """closed profile extruded by w, centred. axis x: pts are (y,z). axis y: pts are (x,z)"""
    m=np.eye(4); m[:3,:3]=[[0,0,1],[1,0,0],[0,1,0]] if axis=="x" else [[1,0,0],[0,0,-1],[0,1,0]]; return T(m)*Pos(0,0,-w/2)*flat(pts,w)
def shell(z0,z1,off,n=72,step=8.):
    """the leg's outline as a solid from z0 to z1, moved inwards by off"""
    k=max(1,round((z1-z0)/step)); V=[]; F=[]
    for i in range(k+1):
        z=z0+(z1-z0)*i/k; c,a,b=L.env(z); a-=off; b-=off
        for j in range(n): t=2*pi*j/n; V.append((c+a*copysign(abs(cos(t))**(2/L.P),cos(t)),b*copysign(abs(sin(t))**(2/L.P),sin(t)),z))
    for i in range(k):
        for j in range(n): a,b=i*n+j,i*n+(j+1)%n; F+=[(a,b,b+n),(a,b+n,a+n)]
    c0=len(V); V+=[(L.env(z0)[0],0,z0),(L.env(z1)[0],0,z1)]
    for j in range(n): F+=[(c0,(j+1)%n,j),(c0+1,k*n+j,k*n+(j+1)%n)]
    return S(m3.Manifold(m3.Mesh(np.array(V,"f4"),np.array(F,"u4"))))
def wire(points,d,bend=2.,n=12):
    """round or flat-ended rod through points, corners as balls"""
    o=[]; q=[np.array(p,float) for p in points]
    for a,b in zip(q,q[1:]): o.append(frame(a,(0,0,1) if abs((b-a)[2])<.9*np.linalg.norm(b-a) else (1,0,0),b-a)*S(m3.Manifold.cylinder(float(np.linalg.norm(b-a)),d/2,d/2,n)))
    return S(m3.Manifold.batch_boolean([w.m for w in o]+[m3.Manifold.sphere(d/2,n).translate(tuple(p)) for p in q[1:-1]],m3.OpType.Add))
def bent(pts,w,t):
    """a flat bar w wide and t thick bent along pts in the x,z plane, centred on y"""
    L_,R_=[],[]; P=[np.array(p,float) for p in pts]
    for i,p in enumerate(P):
        d0=P[i]-P[i-1] if i else P[1]-P[0]; d1=P[i+1]-P[i] if i<len(P)-1 else d0; d0/=np.linalg.norm(d0); d1/=np.linalg.norm(d1); n0,n1=np.array([-d0[1],d0[0]]),np.array([-d1[1],d1[0]]); m=n0+n1; m/=m@n0; L_.append(p+m*t/2); R_.append(p-m*t/2)
    return prof([tuple(p) for p in L_+R_[::-1]],w,"y")
HD={1.6:(3.,1.6,1.5),2:(3.8,2,1.5),2.5:(4.5,2.5,2),3:(5.5,3,2.5)}
def screw(d,l,kind="cap"):
    """head on z=0, shank down to -l, thread as ring grooves"""
    D,H,x=HD[d]; r=d/2; pt={1.6:.35,2:.4,2.5:.45,3:.5}[d]; p=[(0,-l),(r-.25*pt,-l)]; z=-l+.3
    while z<-pt*1.2: p+=[(r,z),(r-.5*pt,z+pt/2)]; z+=pt
    p+=[(r,min(z,-.05)),(r,0)]
    if kind=="cap": return turned(p+[(D/2,0),(D/2,H-.15),(D/2-.15,H),(0,H)],20)-hexa(x,9,H*.5)
    if kind=="button": return turned(p+[(D*.5,0),(D*.5,H*.12),(D*.38,H*.42),(D*.18,H*.55),(0,H*.57)],20)-hexa(x*.8,9,H*.16)
    return turned([(q[0],q[1]) for q in p if q[1]<-(D-d)/2-.15]+[(r,-(D-d)/2-.1),(D*.5,-.1),(D*.5,0),(0,0)],20)-hexa(x*.8,9,-H*.45)
def finish_mesh(m,crease=38.):
    """corner normals: smooth within the crease angle, sharp beyond it"""
    q=m.to_mesh(); V=np.asarray(q.vert_properties)[:,:3].astype("f8"); F=np.asarray(q.tri_verts).astype("i8"); e1=V[F[:,1]]-V[F[:,0]]; e2=V[F[:,2]]-V[F[:,0]]; A=np.cross(e1,e2); l=np.linalg.norm(A,axis=1); k=l>1e-12; F,A,l=F[k],A[k],l[k]; U=A/l[:,None]
    c=F.ravel(); f=np.repeat(np.arange(len(F)),3); o=np.argsort(c,kind="stable"); cs=c[o]; st=np.flatnonzero(np.r_[True,cs[1:]!=cs[:-1]]); ln=np.diff(np.r_[st,len(cs)]); rep=np.repeat(ln,ln); a=np.repeat(np.arange(len(cs)),rep); off=np.repeat(np.cumsum(np.r_[0,rep[:-1]]),rep); b=np.repeat(np.repeat(st,ln),rep)+np.arange(len(a))-off
    fa,fb=f[o[a]],f[o[b]]; w=(U[fa]*U[fb]).sum(1)>cos(radians(crease)); N=np.zeros((len(cs),3)); np.add.at(N,a[w],A[fb[w]]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-30; NN=np.empty_like(N); NN[o]=N
    key=np.c_[c,np.round(NN*200).astype("i8")]; _,ix,inv=np.unique(key,axis=0,return_index=True,return_inverse=True); return V[c[ix]].astype("f4"),NN[ix].astype("f4"),inv.reshape(-1,3).astype("i4")
class Bin(kit.Kit):
    def add(s,id,name,mat,shape,at=None,group="shank",why=""):
        assert mat in kit.MATS,mat; assert id not in s.P,"id used twice: "+id
        if isinstance(shape,list): shape=globals()["group"](shape)
        if shape.m.status()!=m3.Error.NoError or shape.m.num_tri()==0: s.bad.append(id+": empty or broken"); return
        at=[Pos()] if at is None else ([at] if isinstance(at,T) else list(at)); s.P[id]=dict(id=id,name=name,mat=mat,group=group,why=why,T=[[round(float(v),6) for v in q.m[:3].ravel()] for q in at],solids=len(shape.m.decompose()),vol_mm3=round(shape.m.volume(),3)); s.P[id]["_"]=finish_mesh(shape.m)
K=Bin("boards")
def xroom(y,z,off=8.):
    c,a,b=L.env(z); t=abs(y)/(b-off); return c+(a-off)*(1-t**L.P)**(1/L.P) if t<1 else -99.
PL={}; KD={}                                              # kind -> places; kind -> (name, material, shape)
def kind(id,name,mat,shape): KD[id]=(name,mat,shape); PL.setdefault(id,[]); return id
LIB={}
def lib(id,w,h,ht,kinds): LIB[id]=(w,h,ht,kinds)
Z0=.05                                                    # parts stand on pads this thick
# ================================================================ the small parts
def ends(hx,wy,h,t): return group([m*prof([(hx-t,Z0),(hx+.32,Z0),(hx+.10,Z0+h*.32),(hx+.015,Z0+h*.62),(hx,Z0+h+.02),(hx-t,Z0+h+.02)],wy,"y") for m in(Pos(),Rot(0,0,180))])
def pads(px,w,l): return group([Pos(s*px,0,0)*box(w,l,Z0,.12) for s in(-1,1)])
def smd(id,lx,ly,h,mat,nm):
    t=lx*.2; kind(id+"_b",nm+": body",mat,bx(-lx/2+t,lx/2-t,-ly/2,ly/2,Z0+.02,Z0+h)); kind(id+"_e",nm+": white-metal ends and solder","solder",ends(lx/2,ly,h,t)); kind(id+"_p",nm+": pads","pcb_gold",pads(lx/2+.03,lx*.2+.75,ly+.2))
    lib(id,lx+1.,ly+.3,h+.1,[id+"_p",id+"_b",id+"_e"])
smd("c0603",1.6,.8,.75,"ceramic","Ceramic capacitor 1.6 x 0.8"); smd("r0603",1.6,.8,.45,"chip","Resistor 1.6 x 0.8"); smd("c1210",3.2,2.5,1.9,"ceramic","Ceramic capacitor 3.2 x 2.5"); smd("c0402",1.,.5,.45,"ceramic","Ceramic capacitor 1.0 x 0.5"); smd("d_sma",4.2,2.6,2.0,"chip","Suppressor diode"); smd("fb0805",2.,1.25,.9,"steel_black","Ferrite bead 2.0 x 1.25")
# stroke letters for the printing: points on a 4 x 6 grid, strokes parted by spaces
FT=dict(A="00-04-16-36-44-40 03-43",B="00-06-36-45-44-33-03 33-42-41-30-00",C="45-36-16-05-01-10-30-41",D="00-06-26-44-42-20-00",E="46-06-00-40 03-33",F="46-06-00 03-33",G="45-36-16-05-01-10-30-41-43-23",H="00-06 40-46 03-43",I="20-26",J="46-41-30-10-01",K="00-06 46-03-40",L="06-00-40",M="00-06-23-46-40",N="00-06-40-46",O="01-05-16-36-45-41-30-10-01",P="00-06-36-45-44-33-03",Q="01-05-16-36-45-41-30-10-01 22-40",R="00-06-36-45-44-33-03 23-40",S="45-36-16-05-04-42-41-30-10-01",T="06-46 26-20",U="06-01-10-30-41-46",V="06-20-46",W="06-10-23-30-46",X="00-46 06-40",Y="06-23-46 23-20",Z="06-46-00-40")
FT.update({"0":"01-05-16-36-45-41-30-10-01","1":"04-26-20","2":"05-16-36-45-44-00-40","3":"05-16-36-45-44-33-42-41-30-10-01 13-33","4":"30-36-02-42","5":"46-06-03-33-42-41-30-10-01","6":"45-36-16-05-01-10-30-41-42-33-03","7":"06-46-10","8":"13-04-05-16-36-45-44-33-13-02-01-10-30-41-42-33","9":"01-10-30-41-45-36-16-05-04-13-43","-":"03-43","+":"03-43 21-25","/":"00-46",".":"20-21"})
GL={}
def glyph(ch,size,h):
    k=(ch,size,h)
    if k not in GL:
        u=size/6; w=size*.15; o=[]
        for st in FT[ch].split():
            q=[(int(a[0])*u,int(a[1])*u) for a in st.split("-")]
            for a,b in zip(q,q[1:]): d=hypot(b[0]-a[0],b[1]-a[1]); o.append(Pos((a[0]+b[0])/2,(a[1]+b[1])/2,h/2)*Rot(0,0,degrees(atan2(b[1]-a[1],b[0]-a[0])))*Box(d+w*.8,w,h))
        GL[k]=group(o)
    return GL[k]
def text(s,size,h=.03,z=0.):
    x=-(len(s)*size*.86-size*.19)/2; return group([moved(glyph(c,size,h),Pos(x+i*size*.86,-size/2,z)) for i,c in enumerate(s) if c!=" "])
kind("sh_b","Current shunt: resistance strip","copper_bar",Pos(0,0,Z0)*(bx(-3.2,3.2,-1.6,1.6,0,.35)+bx(-1.9,1.9,-1.45,1.45,.35,.55))); kind("sh_c","Current shunt: coating","chip",box(3.7,2.8,.35,.3,(0,0,Z0+.55),.1)); kind("sh_t","Current shunt: printed value","label",text("R001",1.,.03,Z0+.9)); kind("sh_s","Current shunt: solder","solder",group([m*prof([(3.2,Z0),(3.75,Z0),(3.32,Z0+.14),(3.2,Z0+.33)],3.2,"y") for m in(Pos(),Rot(0,0,180))])); kind("sh_p","Current shunt: pads","pcb_gold",pads(2.9,2.1,3.6)); lib("shunt",8.2,3.8,1.1,["sh_p","sh_b","sh_c","sh_t","sh_s"])
def gull(n,p,w,t0,h=.78,foot=.45,out=.5,th=.14):
    """row of n bent leads along X, leaving a body face at y=t0 outwards (+Y); and its solder"""
    o=[(t0,h),(t0+out*.5,h),(t0+out*.95,Z0+th),(t0+out+foot,Z0+th),(t0+out+foot,Z0),(t0+out*.75,Z0),(t0+out*.32,h-th),(t0,h-th)]; l=prof(o,w); e=t0+out+foot
    s=prof([(e,Z0),(e+.32,Z0),(e+.10,Z0+th*.55),(e,Z0+th)],w+.05); P0=[Pos((i-(n-1)/2)*p,0,0) for i in range(n)]
    return many(l,P0),many(s,P0),many(bx(-w/2-.05,w/2+.05,t0+out*.6,e+.4,0,Z0),P0)
def chipbody(w,l,h,z=.12,dot=.45,c=.12):
    return box(w,l,h-z,0,(0,0,z),c,.08)-Pos(-w/2+dot*1.9,-l/2+dot*1.9,h-.07)*cyl(dot,.3)
def ic(id,nm,w,l,h,n,p,lw,sides,mark,ms=1.,out=.5,foot=.45):
    """leads on +-Y (sides 2) or all four sides"""
    leads,sol,pd=gull(n,p,lw,l/2,h*.58,foot,out); T=[Rot(0,0,a) for a in((0,180) if sides==2 else(0,90,180,270))]; kind(id+"_b",nm+": moulded body","chip",chipbody(w,l,h,.12,.45 if w>4 else .28)); kind(id+"_l",nm+": row of leads","nickel",leads); kind(id+"_s",nm+": solder on a row of leads","solder",sol); kind(id+"_p",nm+": row of pads","pcb_gold",pd)
    m=mark.split("|"); kind(id+"_t",nm+": printed type mark","label",group([Pos(0,(len(m)/2-.5-i)*ms*1.35,0)*text(q,ms,.02,h) for i,q in enumerate(m)])); lib(id,w+(.6 if sides==2 else 2*(out+foot+.4)),l+2*(out+foot+.4),h+.05,[id+"_b",id+"_t"]+[(q,t) for q in(id+"_l",id+"_s",id+"_p") for t in T])
ic("mcu","Motor processor",10,10,1.4,16,.5,.24,4,"MC-332|K7 0412",1.3); ic("soic","Current amplifier",5,3.9,1.5,4,1.27,.42,2,"IA-3",1.,.55,.6); ic("tssop","Bus transceiver",6.4,4.4,1.05,10,.6,.24,2,"CAN-X",1.); ic("sot","Regulator",2.9,1.5,1.05,3,.95,.36,2,"V3",.8,.35,.35)
def qfn(id,nm,w,n,p,h,mark,mat="chip",ms=1.):
    s=prof([(w/2-.02,Z0),(w/2+.38,Z0),(w/2+.12,Z0+.12),(w/2,Z0+.32),(w/2-.02,Z0+.32)],.28); P0=[Pos((i-(n-1)/2)*p,0,0) for i in range(n)]; T=[Rot(0,0,a) for a in(0,90,180,270)]
    kind(id+"_b",nm+": body",mat,chipbody(w-.04,w-.04,h,Z0,.3)); kind(id+"_s",nm+": soldered edge contacts","solder",many(s,P0)); kind(id+"_p",nm+": pads","pcb_gold",many(bx(-.16,.16,w/2+.02,w/2+.5,0,Z0),P0)); kind(id+"_t",nm+": printed type mark","label",text(mark,ms,.02,h)); lib(id,w+1.1,w+1.1,h+.05,[id+"_b",id+"_t"]+[(q,t) for q in(id+"_s",id+"_p") for t in T])
qfn("drv","Gate driver",7,12,.5,.95,"GD-6",ms=1.4); qfn("imu","Motion sensor",4,6,.6,1.1,"IMU",ms=1.); qfn("pmic","Power manager",5,8,.5,.95,"PM-4",ms=1.1)
# power transistor 5 x 6 x 1, flat package
b=chipbody(5,5.4,1.05,Z0+.25,.4,.18)+bx(-2.45,2.45,-2.6,2.6,Z0,Z0+.26); FX=(-1.905,-.635,.635,1.905); kind("q_b","Power transistor: moulded body","chip",b); kind("q_l","Power transistor: source and gate leads","nickel",many(bx(-.22,.22,-3.1,-2.6,Z0,Z0+.25),[Pos(x,0,0) for x in FX])); kind("q_d","Power transistor: drain tab","nickel",bx(-2.1,2.1,2.6,3.2,Z0,Z0+.25)-[Pos(x,0,0)*bx(-.2,.2,3.0,3.4,0,1) for x in(-1.27,0,1.27)])
kind("q_s","Power transistor: solder fillets","solder",group([Pos(x,0,0)*prof([(-3.1,Z0),(-3.6,Z0),(-3.24,Z0+.1),(-3.1,Z0+.24)],.5) for x in FX]+[prof([(3.2,Z0),(3.85,Z0),(3.36,Z0+.1),(3.2,Z0+.24)],4.3)])); kind("q_p","Power transistor: pads","pcb_gold",group([bx(-2.35,2.35,2.62,4.05,0,Z0)]+[Pos(x,0,0)*bx(-.32,.32,-3.8,-2.62,0,Z0) for x in FX])); kind("q_t","Power transistor: printed type mark","label",group([moved(text("80N10",1.05,.02,1.05),Pos(0,.7,0)),moved(text("412",.9,.02,1.05),Pos(0,-1,0))])); lib("fet",5.4,8.2,1.1,["q_p","q_b","q_l","q_d","q_s","q_t"])
def can(id,nm,r,h):
    s=2*r+.5; k=s/2; e=r*.42; kind(id+"_b",nm+": base","plastic_black",Pos(0,0,Z0)*flat([(-k,-k),(k-e,-k),(k,-k+e),(k,k-e),(k-e,k),(-k,k)],.9)-cyl(r-.35,1,Z0+.55)); kind(id+"_c",nm+": aluminium can","al_bead",turned([(0,Z0+.55),(r-.36,Z0+.55),(r-.36,Z0+.9),(r-.05,Z0+.95),(r,1.35),(r,1.6),(r-.28,1.85),(r-.28,2.0),(r,2.25),(r,h-.35),(r-.35,h),(r-.75,h),(r-.8,h-.1),(0,h-.1)])-[Pos(0,0,h-.1)*Rot(0,0,a)*Box(r*1.5,.16,.14) for a in(0,60,120)])
    kind(id+"_k",nm+": printed minus side","label",Pos(0,0,h-.1)*(Cylinder(r-.85,.04)&bx(-r,-r*.5,-r,r,0,1))); kind(id+"_l",nm+": leads and solder","solder",group([Rot(0,0,a)*bx(s/2,s/2+.7,-.38,.38,Z0,Z0+.2) for a in(0,180)])); kind(id+"_p",nm+": pads","pcb_gold",pads(s/2+.3,1.5,1.3)); lib(id,s+2.,s+.3,h,[id+"_p",id+"_b",id+"_c",id+"_k",id+"_l"])
can("can63","Polymer capacitor, 6.3 across",3.15,5.4); can("can50","Polymer capacitor, 5 across",2.5,4.4)
kind("l_b","Power inductor: pressed body","steel_black",box(6,6,2.7,.8,(0,0,.25),.35)); kind("l_e","Power inductor: clip terminals","solder",group([Rot(0,0,a)*prof([(2.2,Z0),(3.55,Z0),(3.2,Z0+.2),(3.15,1.4),(3.0,1.4),(3.0,.25),(2.2,.25)],3,"y") for a in(0,180)])); kind("l_p","Power inductor: pads","pcb_gold",pads(2.9,1.9,3.4)); kind("l_t","Power inductor: printed value","label",text("4R7",1.7,.03,2.95)); lib("ind",7.8,6.3,3.,["l_p","l_b","l_e","l_t"])
kind("x_b","Crystal: ceramic base","ceramic",box(3.2,2.5,.4,.2,(0,0,Z0))); kind("x_c","Crystal: seam-welded lid","nickel",box(2.8,2.1,.35,.4,(0,0,Z0+.4),.08)); kind("x_s","Crystal: solder","solder",group([Pos(sx*1.75,sy*.85,Z0)*box(.3,.7,.22,.05) for sx in(-1,1) for sy in(-1,1)])); lib("xtal",4.2,2.9,.9,["x_b","x_c","x_s"])
kind("tp_p","Test point: gold pad","pcb_gold",cyl(.55,Z0)); lib("tp",1.4,1.4,.1,["tp_p"])
kind("led_b","Status light: base","plastic_white",box(1.4,.8,.3,0,(0,0,Z0))); kind("led_l","Status light: lens","led",box(1.,.8,.35,0,(0,0,Z0+.3),.08)); kind("led_e","Status light: ends","solder",group([Rot(0,0,a)*bx(.7,1.,-.4,.4,Z0,Z0+.28) for a in(0,180)])); lib("led",2.6,1.3,.8,["led_b","led_l","led_e"])
def conn(id,nm,n,p,d,h,mat="plastic_white",wall=.7):
    """header on the board, mouth towards +Y, latch slot in the roof"""
    w=n*p+2*wall+.6; b=bx(-w/2,w/2,-d/2,d/2,Z0,h)-bx(-w/2+wall,w/2-wall,-d/2+1.1,d/2+1,Z0+.6,h-.55)-bx(-1.4,1.4,-d/2+1.8,d/2+1,h-1,h+1)
    b+=[Pos(s*(w/2+.35),-d/2+1.3,Z0)*box(.7,1.5,.9,.1) for s in(-1,1)]; kind(id+"_b",nm+": housing with latch slot",mat,b); P0=[Pos((i-(n-1)/2)*p,0,0) for i in range(n)]; t=min(.5,p*.4) if p<3 else 1.1; m=(Z0+.6+h-.55)/2
    kind(id+"_c",nm+": contact pins","pcb_gold",many(bx(-t/2,t/2,-d/2+1.1,d/2-.6,m-min(t,.5)/2,m+min(t,.5)/2),P0)); kind(id+"_l",nm+": soldered tails","solder",many(prof([(-d/2,Z0),(-d/2,Z0+.45),(-d/2-.35,Z0+.40),(-d/2-.9,Z0+.18),(-d/2-1.2,Z0)],t+.05),P0)); kind(id+"_p",nm+": pads","pcb_gold",many(bx(-t/2-.1,t/2+.1,-d/2-1.5,-d/2,0,Z0),P0)); lib(id,w+1.6,d+3.,h,[id+"_b",id+"_c",id+"_l",id+"_p"])
conn("j6","6-way signal connector",6,1.25,4.4,3.2); conn("j4","4-way signal connector",4,1.25,4.4,3.2); conn("j10","10-way signal connector",10,1.25,4.4,3.2); conn("jp","3-way power connector",3,3.9,7.5,5.2,"plastic_black",1.); conn("jp2","2-way power connector",2,3.9,7.5,4.6,"plastic_black",1.)
kind("fc_b","Flat cable socket: housing","plastic_white",bx(-6,6,-1.6,1.2,Z0,1.6)-bx(-5.2,5.2,-.4,3,.5,1.1)); kind("fc_l","Flat cable socket: flip latch","plastic_black",bx(-5.9,5.9,1.25,2.2,Z0,1.4,.15)); kind("fc_t","Flat cable socket: soldered tails","solder",many(prof([(-1.6,Z0),(-1.6,.35),(-1.9,.3),(-2.5,Z0)],.24),[Pos((i-9.5)*.5,0,0) for i in range(20)])); lib("ffc",12.4,5.2,1.7,["fc_b","fc_l","fc_t"])
# ================================================================ a board
class Board:
    def __init__(s,id,nm,x0,x1,v0,v1,h0,h1,holes,rnd=3.,hd=2.7):
        """back face x0, front face x1; heights v0..v1; half widths h0 at the foot, h1 at the top"""
        s.id,s.nm,s.x0,s.x1,s.v0,s.v1,s.h0,s.h1,s.holes=id,nm,x0,x1,v0,v1,h0,h1,holes; s.F=X(x1,0,0); s.occ=[(u-2.5,u+2.5,v-2.5,v+2.5) for u,v in holes]; s.silk=[]; s.n={}; s.rnd,s.hd=rnd,hd; s.wall=99.
    def back(s,wall):
        """the same board's rear face, u mirrored"""
        q=Board.__new__(Board); q.__dict__.update(s.__dict__); q.F=frame((s.x0,0,0),(0,-1,0),(-1,0,0)); q.occ=[(u-3.2,u+3.2,v-3.2,v+3.2) for u,v in s.holes]; q.silk=[]; q.n={}; q.wall=wall; q.rear=True; return q
    def hw(s,v): return s.h0+(s.h1-s.h0)*(v-s.v0)/(s.v1-s.v0)
    def fits(s,u,v,w,h,ht,m=.12):
        a,b,c,d=u-w/2-m,u+w/2+m,v-h/2-m,v+h/2+m
        if c<s.v0+.5 or d>s.v1-.5 or max(abs(a),abs(b))>min(s.hw(c),s.hw(d))-.6 or ht>s.wall: return False
        if any(a<q[1] and b>q[0] and c<q[3] and d>q[2] for q in s.occ): return False
        return getattr(s,'rear',False) or not any(xroom(x,y,7.6)<s.x1+ht for x in(a,b) for y in(c,d))
    def put(s,part,u,v,rot=0,ref=None,box_=True,refat=None):
        w,h,ht,ks=LIB[part]; W,H=(h,w) if rot%180 else (w,h)
        if box_ and not s.fits(u,v,W,H,ht,-.3): print("  tight:",s.id,part,u,v,"room %.1f"%(min(xroom(x,y,7.6) for x in(u-W/2,u+W/2) for y in(v-H/2,v+H/2))-s.x1),"needs",ht,"edge %.1f"%(s.hw(v-H/2)-abs(u)-W/2),[q for q in s.occ if u-W/2+.3<q[1] and u+W/2-.3>q[0] and v-H/2+.3<q[3] and v+H/2-.3>q[2]])
        s.occ.append((u-W/2,u+W/2,v-H/2,v+H/2)); at=s.F*Pos(u,v,0)*Rot(0,0,rot)
        for k in ks: q,t=k if isinstance(k,tuple) else (k,Pos()); PL[q].append(at*t)
        if box_:
            a,b=W/2+.02,H/2+.02
            for sx in(-1,1):
                for sy in(-1,1): s.silk+=[bx(*sorted((u+sx*a,u+sx*(a-1.))),*sorted((v+sy*b,v+sy*(b-.13))),0,.03),bx(*sorted((u+sx*a,u+sx*(a-.13))),*sorted((v+sy*(b-.13),v+sy*(b-1.))),0,.03)]
        if ref: s.name(ref,*(refat or (u,v+H/2+.65)))
    def name(s,t,u,v,size=.95,rot=0,force=False):
        w=len(t)*size*.86; a,b=(w,size) if not rot else (size,w)
        if not force and not s.fits(u,v,a,b,.05,0): return False
        s.occ.append((u-a/2,u+a/2,v-b/2,v+b/2)); s.silk.append((t,size,u,v,rot)); return True
    def tag(s,p): s.n[p]=s.n.get(p,0)+1; return p+str(s.n[p])
    def finish(s,extra=None):
        t=s.x1-s.x0; f=m3.CrossSection([ccw([(-s.h0,s.v0),(s.h0,s.v0),(s.h1,s.v1),(-s.h1,s.v1)])]).offset(-s.rnd,m3.JoinType.Round,2,24).offset(s.rnd,m3.JoinType.Round,2,24); b=Pos(0,0,-t)*S(f.extrude(t))
        for u,v in s.holes: b-=Pos(u,v,0)*Cylinder(s.hd/2,9)
        if extra is not None: b-=extra
        K.add(s.id+"_pcb",s.nm+": board","pcb",s.F*b,why="carries and joins the parts")
        K.add(s.id+"_rings",s.nm+": plated holes","pcb_gold",many(tube(2.5,s.hd/2,.05),[s.F*Pos(u,v,0) for u,v in s.holes]))
        B=[]
        for q in s.silk:
            if not isinstance(q,tuple): B.append(q); continue
            t_,size,u,v,rot=q; B.append(moved(text(t_,size),Pos(u,v,0)*Rot(0,0,rot)))
        if B: K.add(s.id+"_print",s.nm+": white printing","label",moved(group(B),s.F))
import json,os
SM=[("c0603","C",5),("r0603","R",5),("fb0805","L",.4),("c0402","C",1)]
def vconn(id,nm,n,p,mat="plastic_white"):
    """header with its mouth away from the board: the plug goes in along -x of the leg, from the front"""
    w=n*p+3.; b=box(w,4.4,4.3,.4,(0,0,Z0),.2)-box(w-1.4,3.,6,.3,(0,0,1.1))-bx(-1.3,1.3,1.,3,2.2,6); P0=[Pos((i-(n-1)/2)*p,0,0) for i in range(n)]; t=min(.5,p*.4) if p<3 else 1.1; b-=many(bx(-t/2,t/2,-2.6,.25,Z0,.9)+bx(-t/2,t/2,-.25,.25,.6,1.2),P0)
    kind(id+"_b",nm+": housing",mat,b); kind(id+"_c",nm+": contact pins","pcb_gold",many(bx(-t/2,t/2,-.25,.25,.6,3.9)+bx(-t/2,t/2,-2.6,.25,Z0+.35,.9),P0)); kind(id+"_l",nm+": soldered tails","solder",many(bx(-t/2,t/2,-2.6,-2.2,Z0,Z0+.35),P0)); kind(id+"_p",nm+": pads","pcb_gold",many(bx(-t/2-.1,t/2+.1,-2.75,-2.,0,Z0),P0)); lib(id,w+.2,5.2,4.4,[id+"_b",id+"_c",id+"_l",id+"_p"])
vconn("v6","6-way signal socket, facing forward",6,1.25); vconn("v4","4-way signal socket, facing forward",4,1.25); vconn("v2","2-way brake socket, facing forward",2,2.5,"plastic_black"); vconn("vp2","2-way power socket, facing forward",2,3.9,"plastic_black")
kind("ff_b","Film tail socket, 4 way: housing","plastic_white",bx(-3.3,3.3,-1.6,1.2,Z0,1.6)-bx(-2.3,2.3,-.4,3,.5,1.1)); kind("ff_l","Film tail socket: flip latch","plastic_black",bx(-3.2,3.2,1.25,2.2,Z0,1.4,.15)-bx(-2.3,2.3,1,3,.5,1.1)); kind("ff_t","Film tail socket: soldered tails","solder",many(prof([(-1.65,Z0),(-1.65,.35),(-1.9,.3),(-2.5,Z0)],.4),[Pos(i-1.5,0,0) for i in range(4)])); lib("ff4",6.8,5.2,1.7,["ff_b","ff_l","ff_t"])
kind("bz_b","Beeper: housing","chip",box(5.,5.,2.2,.3,(0,0,Z0))-Pos(-1.4,1.4,1.6)*cyl(.5,2)); kind("bz_s","Beeper: solder","solder",many(bx(-.5,.5,-.6,.6,0,Z0+.15),[Pos(s*2.2,t*1.7,0) for s in(-1,1) for t in(-1,1)])); kind("bz_t","Beeper: printed plus mark","label",Pos(-1.4,-1.4,Z0+2.19)*(bx(-.6,.6,-.12,.12,0,.03)+bx(-.12,.12,-.6,.6,0,.03))); lib("beep",5.6,5.4,2.4,["bz_b","bz_s","bz_t"])
kind("ba_b","Pressure sensor: housing with its hole","nickel",box(2.,2.,.72,.1,(0,0,Z0))-Pos(.55,.55,.3)*cyl(.2,2)); kind("ba_s","Pressure sensor: solder","solder",many(bx(-.15,.15,-.25,.25,0,Z0+.04),[Pos(u,t*.85,0) for u in(-.6,0,.6) for t in(-1,1)])); lib("baro",2.1,2.3,.85,["ba_b","ba_s"])
import sys; PORT=[]                                                   # what the loom plugs into
def port(name,board,what,at,out,wide,mate,by="",net=None):
    PORT.append(dict(name=name,board=board,carries=what,at=[round(float(v),2) for v in at],out=out,wide=wide,mate=mate,maker=by))
    if net:      # a socket of our own boards: contact by contact, from the netlist
        b,r_=net; N_=json.load(open(f"{_H}/{b}.json")); q=next(q for q in N_["parts"] if q["ref"]==r_); k,y,z,t,sd=json.load(open(f"{_H}/place_{b}.json"))["parts"][r_]; o=[]
        for a,f,n in q["pins"]:
            u=PLC.PK[k][3][a][0]; o.append(dict(contact=int(a),what=f,net=n or "spare, no wire",at=[round(float(at[0]),2)]+[round(v,3) for v in((y+u,z) if t==0 else (y,z+u))]))
        assert t in(0,90) and sd=="f"; PORT[-1].update(ref=r_,contacts=o)
# ================================================================ the room between the closed frames, agreed with the frame's owner
OPN=[(140,19.),(152,20.),(182,22.2),(206,25.),(230,27.5),(254,30.),(272,31.7),(290,33.),(430,35.),(480,35.)]
def yin(z): return float(np.interp(z,[q[0] for q in OPN],[q[1] for q in OPN]))
def xe(z): c,a,_=L.env(z); return c+L.FR*a               # the front edge of a side frame
def edge(z0,z1):
    """everything behind the frames' front edges"""
    zs=np.linspace(z0,z1,int((z1-z0)/4)+2); return prof([(-60,z0)]+[(xe(z),z) for z in zs]+[(-60,z1)],140,"y")
def opening(z0,z1,gap=.4,x0=-20.,x1=70.):
    zs=np.linspace(z0,z1,int((z1-z0)/4)+2); return Pos((x0+x1)/2,0,0)*prof([(-yin(z)+gap,z) for z in zs]+[(yin(z)-gap,z) for z in zs[::-1]],x1-x0,"x")
EDGE=edge(150.,290.); OPEN=opening(150.,290.); EDGE2=edge(430.,478.); OPEN2=opening(430.,478.); SKIN=shell(150.,290.,2.3); SKIN2=shell(430.,478.,2.3)
def yf(z): return yin(z)+(3.2 if z<300 else 5. if z<445 else 4.5)          # where a screw stands: the frames' edge leans outwards going back, so the bore stands well outside its inner side
LUG=1.2                                                    # thickness of every lug under its screw head; the head is thin (3.5 wide, .7 deep) so that it stays under the covers
FOOT=[]                                                   # (what, x, y, z) where an M2 countersunk screw goes into a frame's front edge, along -x
def foot(z,s,who,h=4.,t=LUG,y0=None):
    """a lug lying on the front edge of a frame at height z; its screw stands at yf"""
    y1=yf(z)+2.5; a=yin(z)-3. if y0 is None else y0; FOOT.append((who,xe(z),s*yf(z),z)); return (bx(xe(z)-1.5,xe(z)+t,s*a,s*y1,z-h/2,z+h/2)-(EDGE if z<300 else EDGE2))&(SKIN if z<300 else SKIN2)
def footcut(z,s): x=xe(z); y=s*yf(z); return group([X(x-2,y,z)*cyl(1.1,9),X(x+LUG-.8,y,z)*cone(1.05,1.85,.8),X(x+LUG-.01,y,z)*cyl(2.12,40)])
# ================================================================ the motor drive: moteus n1, placed from its own layout
N1=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"n1","layout.json")))
ZA,XA=168.5,18.8; ZK,XK=227.,23.0; T1=1.6                  # foot and front face of the ankle's and the knee's drive
NF=[X(XA,0,ZA+23)*Rot(0,0,-90)*Pos(-23,-23,0),X(XK,0,ZK+23)*Rot(0,0,-90)*Pos(-23,-23,0)]    # the maker's own x, y (0 to 46), seen from the front, a quarter turn clockwise: the edge with the five big pads on top
LEFT=(("J1","CAN1","AUX1","AUX2","J3","SWD"),)*2            # sockets on the front are taken off both drives: the cooling plate lies there, everything is wired from the rear
def nplace(e):
    r=e[5]; a=float(r.strip("MR") or 0); return Pos(e[3],e[4],-T1)*Rot(0,0,a)*Rot(0,180,0) if r[0]=="M" else Pos(e[3],e[4],0)*Rot(0,0,a)
def leads(pk,w,l,h,th=.15):
    """leads and solder straight from the maker's pads, for a body w x l"""
    A,B=[],[]
    for x,y,dx,dy,r in pk["smd"]:
        if r%180: dx,dy=dy,dx
        if abs(x)<w/2-.3 and abs(y)<l/2-.3 and min(dx,dy)>1.4: continue                    # the pad under the belly
        ox=abs(x)+dx/2-w/2; oy=abs(y)+dy/2-l/2; sx,sy=(1 if x>0 else -1),(1 if y>0 else -1)
        if ox>=oy and ox>.05:
            t=min(dy*.75,2.); e=max(abs(x)+dx/2-.3,w/2+.14); A+=[bx(sx*(w/2),sx*e,y-t/2,y+t/2,Z0,Z0+th),bx(sx*(w/2),sx*(w/2+.12),y-t/2,y+t/2,Z0,max(h*.5,.2))]; B.append(Pos(0,y,0)*prof([(sx*e,Z0),(sx*(e+.28),Z0),(sx*e,Z0+th)],t+.05,"y"))
        elif oy>.05:
            t=min(dx*.75,4.2); e=max(abs(y)+dy/2-.3,l/2+.14); A+=[bx(x-t/2,x+t/2,sy*(l/2),sy*e,Z0,Z0+th),bx(x-t/2,x+t/2,sy*(l/2),sy*(l/2+.12),Z0,max(h*.5,.2))]; B.append(Pos(x,0,0)*prof([(sy*e,Z0),(sy*(e+.28),Z0),(sy*e,Z0+th)],t+.05,"x"))
    return A,B
CHIP=dict(C1206=(3.2,1.6,1.6),C1206_NOBORDER=(3.2,1.6,1.6),C0603=(1.6,.8,.8),C0402=(1.,.5,.5),R0402=(1.,.5,.35),C0805=(2.,1.25,1.25),R0805=(2.,1.25,.5))      # long, wide, high: from the size in the name
ICS={"SOP_ADVANCE_8":(4.9,5.1,.95,"Power transistor, 80 V"),"SOP_ADVANCE_8_VIAS":(4.9,5.1,.95,"Power transistor, 80 V"),"WQFN-40":(6.,6.,.75,"Gate driver"),"QFN50P700X700X60-49N":(7.,7.,.6,"Motor processor"),"TSSOP14":(4.4,5.,1.2,"Rotor angle chip, not used here"),"SOIC8":(4.9,3.9,1.5,"CAN transceiver"),"D14":(8.6,3.9,1.5,"RS-422 transceiver"),"21-0487A_MXM":(2.,2.,.8,"5 V converter"),"BGA9C50P3X3_165X187X66":(1.65,1.87,.66,"3.3 V converter"),"SODFL1608X70N":(1.2,.8,.7,"Small diode"),"DO214AA":(4.4,3.6,2.3,"Surge diode 51 V"),"M1206":(2.2,1.6,.6,"Current shunt 0.5 milliohm")}
NK={}                                                     # (package, part number) -> kinds
def nkind(e):
    n,val,pk,mpn=e[0],e[1],e[2],e[8] or e[1]; p=N1["pk"][pk]; k=(pk.replace("_NOBORDER","").replace("_VIAS",""),mpn)
    if k in NK: return NK[k]
    i=str(len(NK)); r=[]; tag=f" ({mpn})"
    def a(s,nm,mat,sh): r.append(kind("n1_"+i+s,"Motor drive: "+nm+tag,mat,sh))
    sp=lambda c:np.ptp([q[c] for q in p["smd"]])
    if pk in CHIP:
        lx,ly,h=CHIP[pk]; t=lx*.2; cap=pk[0]=="C"; nm=("Ceramic capacitor " if cap else "Resistor ")+val+f", {lx:g} x {ly:g}"
        a("b",nm,"ceramic" if cap else "chip",bx(-lx/2+t,lx/2-t,-ly/2,ly/2,Z0+.02,Z0+h)); a("e",nm+": ends and solder","solder",ends(lx/2,ly,h,t))
    elif pk=="LED0603": a("b","Status light: base","plastic_white",box(1.,.8,.3,0,(0,0,Z0))); a("l","Status light: lens","led",box(1.,.8,.4,0,(0,0,Z0+.3),.08)); a("e","Status light: ends and solder","solder",group([Rot(0,0,q)*bx(.5,.95,-.4,.4,Z0,Z0+.3) for q in(0,180)]))
    elif pk in ICS:
        w,l,h,nm=ICS[pk]
        if pk in("DO214AA","SODFL1608X70N","M1206") and sp(1)>sp(0): w,l=l,w
        if pk=="TSSOP14" and sp(1)>sp(0): w,l=l,w
        if pk in("SOIC8","D14") and len({round(q[0],1) for q in p["smd"]})<3: w,l=l,w
        a("b",nm+": body","copper_bar" if pk=="M1206" else "chip",box(w,l,h,0,(0,0,Z0+.02),min(.12,h*.15))-Pos(-w/2+min(w,l)*.18,-l/2+min(w,l)*.18,Z0+h-.05)*cyl(min(w,l)*.07,.3)); A,B=leads(p,w,l,h)
        if pk.startswith("BGA"): a("k",nm+": solder balls","solder",many(cyl(.13,.06,Z0-.04),[Pos(q[0],q[1],0) for q in p["smd"]])); A=B=[]
        if A: a("l",nm+": leads","nickel",group(A))
        if B: a("s",nm+": solder","solder",group(B))
    elif pk.startswith("IND"):
        w,l,h=(4.,4.,1.8) if "4018" in pk else (2.4,1.9,1.2); a("b","Converter coil","steel_black",box(w,l,h,.4,(0,0,Z0+.08),.2)); A,B=leads(p,w,l,.2); a("s","Converter coil: ends and solder","solder",group(A+B+[Pos(q[0],q[1],Z0)*box(q[2]*.7,q[3]*.7,.08) for q in p["smd"]]))
    elif pk.startswith("JST") or pk.startswith("XT30"):
        tabs=lambda q:q[3]>2 and q[2]<1.2 and abs(q[1])>1
        if "GHS" in pk: m=int(pk[6:8]); w=(m-1)*1.25+4.5; ys=(-2.45,1.6) if m!=8 else (-4.3,-.25); d=-1; h=4.35; pt=1.25; nm=f"Signal socket, {m} way"
        elif "PH" in pk: m=3; w=9.9; ys=(-3.73,3.87); d=1; h=5.5; pt=2.; nm="CAN socket, 3 way"
        elif "ZR" in pk: m=6; w=12.; ys=(-.9,5.3); d=1; h=3.7; pt=1.5; nm="Programming socket, 6 way"
        else: m=2; w=13.3; ys=(3.6,12.9); d=1; h=5.; pt=5.; nm="Power plug XT30"
        yb,ym=(ys if d>0 else ys[::-1]); b=box(w,ys[1]-ys[0],h,.5 if m>2 else 2.2,(0,(ys[0]+ys[1])/2,Z0),.25)-bx(-w/2+.8,w/2-.8,yb+d*1.3,ym+d,Z0+.7,Z0+h-.75); xs=[(j-(m-1)/2)*pt for j in range(m)]
        if m>2:
            a("b",nm+": housing","plastic_white",b-bx(-1.2,1.2,yb+d*2.2,ym+d,h-1,h+1)); a("c",nm+": pins","pcb_gold",group([bx(x-.22,x+.22,yb+d*1.25,ym-d*.7,h*.45,h*.45+.4) for x in xs]))
            a("s",nm+": tails, tabs and solder","solder",group([bx(q[0]-(q[3] if q[2]>q[3] and abs(q[1])<.1 else q[2])*.4,q[0]+(q[3] if q[2]>q[3] and abs(q[1])<.1 else q[2])*.4,q[1]-(q[2] if q[2]>q[3] and abs(q[1])<.1 else q[3])*.42,q[1]+(q[2] if q[2]>q[3] and abs(q[1])<.1 else q[3])*.42,Z0,Z0+.3) for q in p["smd"]])-[bx(-w/2,w/2,*ys,Z0-1,9)])
        else:
            pin=[Pos(x,yb+1.25,Z0+h/2)*Rot(-90,0,0)*cyl(1.,ym-yb-1.9) for x in xs]+[wire([(x,yb+1.3,Z0+h/2),(x,0,Z0+h/2),(x,0,-T1-.8)],1.8) for x in xs]
            a("b",nm+": housing","plastic_black",(b+bx(-w/2+1,w/2-1,2.4,3.7,Z0,Z0+4.6)+[Pos(x*1.1,10,-T1-.2)*cyl(.55,T1+.8) for x in(-5,5)])-pin); a("c",nm+": pins","pcb_gold",group(pin)); a("s",nm+": solder","solder",group([Pos(x,0,-T1-.6)*(cone(.95,1.8,.6)-cyl(.9,2,-1)) for x in xs]))
    else: raise SystemExit("not drawn: "+pk)
    NK[k]=r; return r
cnt=0
for e in N1["el"]:
    if e[6]=="0" or e[2] in("M2.5MOUNT","1X2","1X3","PH2X4","24AWG_PAD","16AWG_TERM") or e[2].startswith("SHORT"): continue
    for q in nkind(e): PL[q]+=[f*nplace(e) for f,z in zip(NF,LEFT) if e[0] not in z]
    cnt+=1
print("motor drive: parts placed from its layout",cnt)
Et={e[0]:e for e in N1["el"]}; STUD=[Et[k][3:5] for k in "ABC"]
b=Pos(0,0,-T1)*S(m3.CrossSection([ccw(rr(46,46,3.,8))]).translate((23,23)).extrude(T1)); hol=[]; rim=[]
for e in N1["el"]:
    for x,y,dm,dr in N1["pk"][e[2]]["pad"]:
        if dr>=.6: q=nplace(e)*Pos(x,y,0); hol.append((float(q.m[0,3]),float(q.m[1,3]),dr)); rim.append(dm/2 if dm>dr else dr/2+.3)      # the ring as the maker's layout gives it; where it gives none, 0.3 wide, assumed
HOL=group([Pos(x,y,-T1/2)*Cylinder(d/2,9) for x,y,d in hol])
K.add("n1_board","Motor drive: bare board, moteus n1","pcb",b-HOL,NF,why="one for each motor: turns battery current into three phase currents")
pd=[]
for e in N1["el"]: pd+=[nplace(e)*Pos(x,y,0)*Rot(0,0,r)*box(dx,dy,Z0) for x,y,dx,dy,r in N1["pk"][e[2]]["smd"]]
K.add("n1_pads","Motor drive: gold pads","pcb_gold",group(pd)-HOL,NF); K.add("n1_vias","Motor drive: plated holes","pcb_gold",group([Pos(x,y,0)*tube(d/2+.13,d/2,.02) for x,y,d in N1["via"]]+[Pos(x,y,0)*tube(o,d/2,.04) for (x,y,d),o in zip(hol,rim) if d<2.5]),NF)
K.add("n1_print","Motor drive: white printing","label",group([moved(text(t,s),Pos(x,y,0)) for t,s,x,y in(("A",1.6,5.,36.4),("B",1.6,5.,20.4),("C",1.6,5.,10.4),("MOTEUS N1",1.2,30.,28.2))]),NF)
# ---- wires leave from the rear: phases and battery at the maker's 16AWG pads, CAN at the rear pads of CAN2, the motor's angle sensor at the through holes of AUX2 (AUX2H), winding sensor at TEMP
F0,F1=NF; BIG=[("phase_A","motor phase","A"),("power_minus","battery minus","VN"),("phase_B","motor phase","B"),("power_plus","battery plus","VP"),("phase_C","motor phase","C")]
K.add("big_solder","Solder in the hole of a motor or battery wire","solder",cyl(1.33,T1+.9,-T1-.45)+cone(1.9,1.35,.45,.02)+(cone(1.35,1.9,.43,-T1-.45))+cyl(.8,.2,-T1-.6),[f*Pos(*Et[k][3:5],0) for f in NF for _,_,k in BIG],why="holds the wire's end, 16 AWG at most; the wire itself is the loom's")
at=lambda f,x,y,h:(f*Pos(x,y,h)).m[:3,3]
for f,nm in zip(NF,("ankle","knee")):
    r=nm+" stage"; W="soldered on the bench, before the stage goes on its plate"
    for n_,w_,k in BIG: port(nm+"_"+n_,r,w_,at(f,*Et[k][3:5],-T1-.45),(-1,0,0),(0,1,0),"wire end through the plated hole, 2.7 wide, from the rear; laid flat upwards over the board's top edge; "+W,"16AWG_TERM")
    port(nm+"_can",r,"CAN high, CAN low, ground: three thin wires",at(f,33.4,7.6,-T1-.1),(-1,0,0),(0,0,1),"pads 2.0 apart at the rear, those of CAN2 (S3B-PH-SM4-TB), left without a socket; "+W)
    port(nm+"_motor_sensor",r,"the motor's own angle sensor: 3.3 V, ground, clock, MISO, MOSI, select: AUX2, holes AUX2H: 3.3 V 4, ground 6, clock A 7, MISO B 5, MOSI C 3, select D 1, read in the schematic of the maker",at(f,7.85,43.3,-T1-.1),(-1,0,0),(0,0,1),"through holes 1.27 apart in two rows of four (AUX2H), from the rear; "+W); port(nm+"_winding",r,"winding temperature sensor",at(f,39.2,42.7,-T1-.1),(-1,0,0),(0,1,0),"two through holes TEMP, from the rear; "+W)
# ================================================================ parts of our own boards, placed from the netlist: v2/circuits/<board>.json, place_<board>.json (v2/place.py), track_<board>.json (v2/track.py)
import json as _j; _H=os.path.join(os.path.dirname(os.path.abspath(__file__)),"circuits"); sys.path.insert(0,os.path.dirname(_H)); import place as PLC, track as TRK
CH={}      # package -> [kinds], without pads: the pads are one gold piece for each board, drawn from the same list as the tracks
def bump(x,y,w,l,h=.14): return Pos(x,y,Z0)*box(w,l,h,min(w,l)*.2,(0,0,0),.05)
def chip2(id,nm,lx,ly,h,mat):
    t=lx*.2; kind(id+"_b",nm+": body",mat,bx(-lx/2+t,lx/2-t,-ly/2,ly/2,Z0+.02,Z0+h)); kind(id+"_e",nm+": white-metal ends and solder","solder",ends(lx/2,ly,h,t)); CH[id]=[id+"_b",id+"_e"]
for a in(("r0402","Resistor 1.0 x 0.5",1.,.5,.35,"chip"),("c0402","Ceramic capacitor 1.0 x 0.5",1.,.5,.5,"ceramic"),("c0603","Ceramic capacitor 1.6 x 0.8",1.6,.8,.8,"ceramic"),("r0805","Resistor 2.0 x 1.25, for higher voltage",2.,1.25,.5,"chip"),("c0805","Capacitor 2.0 x 1.25",2.,1.25,1.25,"ceramic"),("c1206","Ceramic capacitor 3.2 x 1.6",3.2,1.6,1.6,"ceramic"),("r1206","Current shunt 3.2 x 1.6",3.2,1.6,.65,"chip"),("c1210","Ceramic capacitor 3.2 x 2.5",3.2,2.5,1.9,"ceramic"),("smb","Suppressor diode SMB",4.3,3.6,2.3,"chip"),("smbf","Flat diode SMB",4.3,3.6,1.,"chip"),("sma","Suppressor diode SMA",4.2,2.6,2.2,"chip"),("sod","Small diode",1.3,.8,.7,"chip"),("ind4","Coil 4 x 4 x 1.8, pressed",4.,4.,1.8,"steel_black")): chip2("p_"+a[0],*a[1:])
def legs(id,nm,w,l,h,lw,out,foot):
    """moulded body with a bent leg at every pin of the package"""
    pin=[q for a,q in PLC.PK[id][3].items() if a not in("EP","1","2","3") or id not in("sot3",)]; pin=sorted({(round(x,3),round(y,3)) for x,y in PLC.PK[id][3].values() if (x,y)!=(0,0)}); g=[]; s=[]
    for x,y in pin:
        a,b,_=gull(1,1.,lw,l/2,h*.58,foot,out); T_=Pos(x,0,0)*Rot(0,0,0) if y>0 else Pos(x,0,0)*Rot(0,0,180); g.append(T_*a); s.append(T_*b)
    i="p_"+id; kind(i+"_b",nm+": moulded body","chip",chipbody(w,l,h,.12,.45 if w>4 else .25)); kind(i+"_l",nm+": bent legs","nickel",group(g)); kind(i+"_s",nm+": solder","solder",group(s)); CH[i]=[i+"_b",i+"_l",i+"_s"]
legs("so8","Converter chip, 8 legs",4.9,3.9,1.6,.42,.5,.55); legs("ts8","Current amplifier, 8 legs",3.,4.4,1.05,.25,.45,.5); legs("ddf8","Small chip, 8 legs",2.9,1.6,1.,.3,.22,.32); legs("sot5","Small chip, 5 legs",2.9,1.6,1.05,.4,.22,.32); legs("sot3","Small transistor, 3 legs",2.9,1.3,1.,.4,.25,.35)
def flatp(id,nm,w,l,h,sw,sl,mat="chip",skip=()):
    """flat package: solder at the edge of each contact"""
    i="p_"+id; o=[]
    for a,(x,y) in PLC.PK[id][3].items():
        if a in skip or a=="EP": continue
        ex,ey=(sl,sw) if abs(x)/w>abs(y)/l else (sw,sl); o.append(bump(x,y,ex,ey))
    b=chipbody(w-.04,l-.04,h,Z0+.02,min(.3,w*.09)); kind(i+"_b",nm+": body",mat,b); kind(i+"_s",nm+": solder","solder",group(o)-bx(-w/2+.02,w/2-.02,-l/2+.02,l/2-.02,0,h)); CH[i]=[i+"_b",i+"_s"]
flatp("qfn48","Processor, 48 contacts",7.,7.,.55,.24,.75); flatp("qfn32","Processor, 32 contacts",5.,5.,.55,.24,.75); flatp("wson8","Driver for two transistors",4.,4.,.75,.3,.75); flatp("son33","Transistor 3.3 x 3.3",3.3,3.3,1.,.34,.7,"chip",("5",)); flatp("lga14","Motion sensor",2.5,3.,.83,.24,.45); flatp("lga10","Pressure sensor",2.,2.,.8,.24,.55,"nickel")
kind("p_radio_c","Radio module 7.3 x 11: carrier","pcb",box(7.3,11.,.4,.1,(0,0,Z0))); kind("p_radio_b","Radio module: moulding over chip and clock","chip",box(7.1,7.6,.9,.1,(0,-1.6,Z0+.4),.08)); kind("p_radio_a","Radio module: aerial chip","ceramic",box(5.2,1.6,.8,.1,(0,4.1,Z0+.4),.06)); kind("p_radio_s","Radio module: solder at the edge","solder",group([bump(s*3.72,-4.6+i*.9,.3,.4,.2) for s in(-1,1) for i in range(9)])); CH["p_radio"]=["p_radio_c","p_radio_b","p_radio_a","p_radio_s"]
def vconn_key(id,nm,n,p,off,mat):
    """like vconn, its latch slot beside the middle: the plug goes in one way round only, and no other plug fits"""
    w=n*p+3.; b=box(w,4.4,4.3,.4,(0,0,Z0),.2)-box(w-1.4,3.,6,.3,(0,0,1.1))-bx(off-1.3,off+1.3,1.,3,2.2,6); P0=[Pos((i-(n-1)/2)*p,0,0) for i in range(n)]; t=1.; b-=many(bx(-t/2,t/2,-2.6,.25,Z0,.9)+bx(-t/2,t/2,-.25,.25,.6,1.2),P0)
    kind(id+"_b",nm+": housing",mat,b); kind(id+"_c",nm+": contact pins","pcb_gold",many(bx(-t/2,t/2,-.25,.25,.6,3.9)+bx(-t/2,t/2,-2.6,.25,Z0+.35,.9),P0)); kind(id+"_l",nm+": soldered tails","solder",many(bx(-t/2,t/2,-2.6,-2.2,Z0,Z0+.35),P0)); lib(id,w+.2,5.2,4.4,[id+"_b",id+"_c",id+"_l"])
vconn("v5","5-way signal socket, facing forward",5,1.25); vconn_key("v3","3-way feed socket, facing forward, latch beside the middle",3,2.5,2.6,"plastic_black")
OLD={"v2":"v2","v3":"v3","v4":"v4","v5":"v5","v6":"v6","vp2":"vp2","fet":"fet","xtal":"xtal","beep":"beep","ff4":"ff4"}; NOPAD=("_p",)
NICE={"STM32G4":"G474","STM32C0":"C092","LMR38":"LMR 38010","LM5109":"5109B","INA240":"INA 240","TPS3436":"3436","TCAN":"1044","TLV755":"T33","LVC1G":"C08","SI7489":"SI 7489","CSD19533":"19533","CSD19537":"19537","SMBJ":"45A","SMAJ":"45A","STPS3H":"3H100","STM32WB":"WB5M"}
def populate(name,F,Bk,DR,edge):
    """all parts, pads, tracks and vias of one board; F front, Bk rear frame (u mirrored there); edge: what has to be kept free of copper"""
    N,P=TRK.pads(name); Q=_j.load(open(f"{_H}/place_{name}.json"))["parts"]; tf=f"{_H}/track_{name}.json"; TT=_j.load(open(tf)) if os.path.exists(tf) else dict(tracks=[],vias=[]); by={p["ref"]:p for p in N["parts"]}; n=0; MK={"f":[],"r":[]}; fr={"f":F,"r":Bk}
    for r,(k,y,z,t,s) in Q.items():
        u=y if s=="f" else -y; at=fr[s]*Pos(u,z,0)*Rot(0,0,t); ks=LIB[OLD[k]][3] if k in OLD else CH.get("p_"+k)
        if k in("charge","fuse","link","tp5","tp2"): ks=[]
        assert ks is not None,(r,k); n+=1
        for q in ks:
            q,m=q if isinstance(q,tuple) else (q,Pos())
            if k in OLD and (q.endswith("_p") or q=="q_t"): continue
            PL[q].append(at*m)
            if q.endswith("_b"): DR[r]=f"boards/{q}[{len(PL[q])-1}]"
        w,h,tall,_=PLC.PK[k]; num=str(by[r].get("number") or ""); nm=next((v for a,v in NICE.items() if a in num),None)
        top={"qfn48":.55,"qfn32":.55,"so8":1.6,"ts8":1.05,"ddf8":1.,"sot5":1.05,"wson8":.75,"son33":1.,"fet":1.05,"smb":2.35,"smbf":1.05,"sma":2.25,"radio":1.35}.get(k)
        if nm and top:
            ls=nm.split(); wid={"qfn48":6.,"qfn32":4.,"so8":4.,"ts8":2.4,"ddf8":2.5,"sot5":2.2,"wson8":3.2,"son33":2.8,"fet":4.,"smb":2.2,"smbf":2.2,"sma":2.2,"radio":5.}[k]; sz=min(1.3,wid/max(len(q) for q in ls)/.86,1.2/len(ls)*(.55 if k in("ddf8","sot5") else 1)); off=-1.6 if k=="radio" else 0
            MK[s].append(Pos(u,z,0)*Rot(0,0,t)*Pos(0,off,0)*group([Pos(0,(len(ls)/2-.5-i)*sz*1.35,0)*text(q,sz,.02,top) for i,q in enumerate(ls)]))
        if k in("smb","smbf","sma","sod"): MK[s].append(Pos(u,z,0)*Rot(0,0,t)*(bx(-.35 if k=="sod" else -1.2,-.2 if k=="sod" else -.85,-.35 if k=="sod" else -1.2,.35 if k=="sod" else 1.2,0,.02)*1 if False else Pos(-.28 if k=="sod" else -1.,0,{"smb":2.35,"smbf":1.05,"sma":2.25,"sod":.75}[k])*box(.14 if k=="sod" else .35,.7 if k=="sod" else 2.4,.02)))
    pd={0:[],1:[]}
    for r,a,q,y,z,w,h,l in P: pd[l].append(Pos(y if l==0 else -y,z,0)*bx(-w/2,w/2,-h/2,h/2,.0,Z0))
    for l,f_,wd in((0,F,"front"),(1,Bk,"rear")):
        if pd[l]: K.add(f"{name}_pads_{wd}",NAMES[name]+f", {wd}: pads","pcb_gold",f_*(group(pd[l])-edge),why="one for every leg in the netlist")
        tr=[q for q in TT["tracks"] if q[1]==l]
        if tr:
            o=[]
            for q,_,y0,z0,y1,z1,w in tr:
                a,b=((y0,z0),(y1,z1)) if l==0 else ((-y0,z0),(-y1,z1)); L_=hypot(b[0]-a[0],b[1]-a[1]); o.append(Pos((a[0]+b[0])/2,(a[1]+b[1])/2,0)*Rot(0,0,degrees(atan2(b[1]-a[1],b[0]-a[0])))*flat(rr(L_+w,w,w*.49,2),.025))
            K.add(f"{name}_tracks_{wd}",NAMES[name]+f", {wd}: tracks under the varnish","pcb",f_*(group(o)-edge),why="as v2/track.py laid them; not checked by a board maker's program")
        if TT["vias"]: K.add(f"{name}_vias_{wd}",NAMES[name]+f", {wd}: plated holes from face to face","pcb_gold",f_*(many(tube(TT.get("via_mm",.5)/2,.12 if TT.get("via_mm",.5)>.45 else .1,.04),[Pos(y if l==0 else -y,z,0) for _,y,z in TT["vias"]])-edge))
        g=MK["f" if l==0 else "r"]
        if g: K.add(f"{name}_marks_{wd}",NAMES[name]+f", {wd}: type marks and cathode stripes on the parts","label",f_*group(g))
    print(name,n,"parts from the netlist,",len(TT["tracks"]),"pieces of track,",len(TT["vias"]),"plated holes"); return DR
NAMES={"main":"Main computer board","node":"Knee sensor and power board","power":"Knee power board"}; DRAWN={}
def refs(name,B,Rr):
    """part numbers printed beside chips, sockets and transistors, where there is room"""
    Q=_j.load(open(f"{_H}/place_{name}.json"))["parts"]; miss=[]
    for s_,b in(("f",B),("r",Rr)):
        if b is None: continue
        b.occ=[q for q in b.occ]; L_=[(r,q) for r,q in Q.items() if q[4]==s_]; box_=[]
        for r,(k,y,z,t,_) in L_: w,h=PLC.PK[k][:2]; w,h=(h,w) if t%180 else (w,h); box_.append((r,y if s_=="f" else -y,z,w,h)); b.occ.append((box_[-1][1]-w/2,box_[-1][1]+w/2,z-h/2,z+h/2))
        for r,u,v,w,h in box_:
            if r[0] in "UQJL" or r in("D1","D20","Y1","R56","F1"):
                if not any(b.name(r,*a) for a in((u,v+h/2+.5,.75),(u,v-h/2-.5,.75),(u-w/2-.5,v,.75,90),(u+w/2+.5,v,.75,90),(u-w/4,v+h/2+.5,.75),(u+w/4,v+h/2+.5,.75),(u-w/4,v-h/2-.5,.75),(u+w/4,v-h/2-.5,.75))): miss.append(r)
    print(name,"numbers without room on the board (they stand in the placement picture only):",miss)
# ================================================================ cooler: one closed aluminium plate before both drives, ribs forward into the air behind the shin; its rear carries the boards, its feet stand on the frames' front edges
HT=Z0+.97; PH_=.5; PA,PK=XA+HT+PH_,XK+HT+PH_; PB=2.                                # rear face of the plate at the ankle's and the knee's drive, and its thickness
PZ=(170.6,215.2,223.6,272.5); PE=[(170.6,25.8),(215.2,25.8),(217.,23.8),(229.4,23.8),(231.4,26.2),(249.4,26.2),(251.4,28.4),(272.5,28.4)]      # its ends and its step; half width by height: it keeps off the covers' lugs on the frames
def plate_x(z): return float(np.interp(z,PZ,(PA,PA,PK,PK)))
TIP=((0,8,12,16,20),{175.5:(2.0,2.2,2.5,2.9,3.7),180:(1.7,1.9,2.2,2.6,3.4),188:(2.5,1.9,1.8,2.2,2.9),196:(3.4,2.9,2.1,1.8,2.5),204:(4.3,3.8,3.1,1.8,2.1),212:(5.,4.5,3.8,2.6,1.9),220:(3.1,2.7,2.,1.2,1.7),228:(1.7,1.3,.9,1.1,1.5),236:(2.1,1.7,1.,1.1,1.5),246:(2.5,2.1,1.5,1.1,1.5),256:(2.9,2.6,2.,1.3,1.6),266:(3.1,2.7,2.1,1.2,1.5),272.5:(2.9,2.5,2.,1.,1.2)})
def shin(y,z,bulge=4.):
    """how far forward a rib may reach: 0.8 short of the front shell as the covers' owner has drawn it (24 Dec, 13:36). TIP: room measured on that solid beyond the simple curve below, whose depth was capped at 12"""
    c,a_,w=L.env(z); a_-=2.4; w-=2.4; u=abs(y)/w; zs=list(TIP[1]); more=float(np.interp(z,zs,[np.interp(abs(y),TIP[0],TIP[1][q]) for q in zs]))
    return min(c+a_*(1-u**L.P)**(1/L.P)+(bulge*sin(pi*(z-160)/145)**.5 if 160<z<305 else 0),plate_x(z)+PB+12.)+more-.8
pz=list(np.linspace(PZ[0],PZ[3],36)); pz=sorted(pz+[PZ[1],PZ[2]])
face=S(m3.CrossSection([ccw([(-w,z) for z,w in PE]+[(w,z) for z,w in PE[::-1]])]).extrude(60)); face=X(0,0,0)*face
plate=[prof([(plate_x(z),z) for z in pz]+[(plate_x(z)+PB,z) for z in pz[::-1]],80,"y")&face]
RP=4.; RB=[RP*i for i in range(-5,6)]; RZ=(174.5,272.5); rz=np.linspace(*RZ,34)
# inner face of the shin cover in front of ribs y 0, 4 .. 20 at the heights rz, least within 1.5 mm up and down: read from the covers' solid of commit 0708dd3. The ribs end 1.0 behind it (air's and frame's owner, 24 Dec)
COVER=[(35.14,35,34.48,33.48,31.82,29.32),(35.48,35.34,34.84,33.84,32.2,29.76),(35.8,35.66,35.16,34.18,32.6,30.2),(36.1,35.96,35.48,34.52,32.98,30.64),(36.44,36.3,35.84,34.9,33.38,31.1),(36.78,36.66,36.2,35.28,33.8,31.58),(37.14,37.02,36.56,35.68,34.22,32.06),(37.5,37.38,36.94,36.06,34.66,32.56),(37.86,37.74,37.3,36.46,35.08,33.04),(38.2,38.08,37.66,36.84,35.48,33.5),(38.52,38.4,38,37.18,35.88,33.94),(38.82,38.7,38.3,37.52,36.24,34.34),(39.08,38.98,38.58,37.8,36.56,34.7),(39.3,39.2,38.82,38.06,36.82,35.02),(39.52,39.42,39.04,38.28,37.08,35.32),(39.7,39.6,39.24,38.5,37.32,35.58),(39.88,39.78,39.42,38.68,37.52,35.82),(40,39.9,39.54,38.84,37.7,36.02),(40.16,40.06,39.7,39,37.88,36.24),(40.3,40.2,39.86,39.16,38.06,36.44),(40.44,40.34,40,39.32,38.24,36.64),(40.56,40.48,40.14,39.48,38.4,36.84),(40.7,40.6,40.28,39.62,38.56,37.02),(40.82,40.74,40.4,39.76,38.72,37.2),(40.96,40.86,40.54,39.9,38.88,37.38),(41.08,41,40.68,40.04,39.02,37.56),(41.22,41.12,40.8,40.18,39.18,37.74),(41.34,41.26,40.94,40.34,39.34,37.92),(41.48,41.38,41.08,40.46,39.5,38.08),(41.56,41.46,41.16,40.56,39.6,38.2),(41.58,41.5,41.18,40.6,39.64,38.26),(41.52,41.44,41.14,40.56,39.6,38.24),(41.44,41.36,41.06,40.48,39.54,38.16),(41.34,41.26,40.96,40.38,39.44,38.06)]
def cover(y,z): return float(np.interp(z,rz,[q[round(abs(y)/RP)] for q in COVER]))-1.0
def rib(y,t=1.,gap=0.):
    return Pos(0,y,0)*prof([(plate_x(z)+PB-.5,z) for z in rz]+[(max(plate_x(z)+PB,min(shin(abs(y)+t/2,z),cover(y,z))-gap),z) for z in rz[::-1]],t,"y")
plate+=[rib(y) for y in RB]
LOC=[(3.,3.),(3.,43.),(43.,3.),(43.,43.)]
plate+=[f*Pos(x,y,.04)*cyl(2.6,HT+PH_+.5) for f in NF for x,y in LOC]
PF=[192.,210.5,233.8,254.2]
def pfoot(z,s): return (bx(xe(z),plate_x(z)+PB,s*23.4,s*(yf(z)+2.2),z-2.3,z+2.3)&SKIN)-EDGE-Pos(-.08,0,0)*EDGE-Pos(.08,0,0)*EDGE
def pcut(z,s): return footcut(z,s)
for s in(-1,1):
    for z in PF: plate.append(pfoot(z,s)); FOOT.append(("plate",xe(z),s*yf(z),z))
pocket=[]
for f in NF:
    pocket.append(f*bx(11.7,46.2,-.4,46.4,0,HT+PH_+.8)-group([f*Pos(x,y,-1)*cyl(2.6,9) for x,y in LOC])); pocket.append(f*bx(-1.,4.2,5.8,40.2,0,HT+PH_+.9)); pocket.append(f*box(4.6,7.6,3.1,.6,(26.4,13.4,0)))
    pocket+=[f*Pos(x,y,-1)*cyl(1.03,4.1) for x,y in LOC]
plate=(group(plate)-bx(-60,60,-60,60,272.5,300.)-(bx(-60,60,-60,60,150.,206.)-shell(148.,208.,2.6)))-pocket-[pcut(z,s) for z in PF for s in(-1,1)]
K.add("plate","Cooling plate: closed sheet with eleven ribs","al_black",plate,why="takes the heat of both drives into the air behind the shin, and keeps the air that comes in from the air that goes out")
K.add("plate_pad","Thermal pad between transistors and plate","silicone",box(7.1,35.8,PH_,.6,(8.05,23.1,HT)),NF,why="lets the heat pass, not the current")
# soft strips between the plate's edge and the frames
sl=[]
for s in(-1,1):
    zs=np.linspace(171.2,214.6,16); st=prof([(xe(z)+.02,z) for z in zs]+[(PA,z) for z in zs[::-1]],1.9,"y"); sl.append(Pos(0,s*24.6,0)*st)
    zs=np.linspace(229.8,272.4,20); w_=lambda z:float(np.interp(z,*zip(*PE)))
    sl.append(Pos(PK+.6,0,0)*Rot(0,0,0)*prof([(s*(w_(z)-1.6),z) for z in zs]+[(s*(yin(z)+1.2),z) for z in zs[::-1]],1.2,"x")&bx(0,99,-60,60,200,300)); sl[-1]=Pos(-1.2,0,0)*sl[-1]
    sl.append(prof([(xe(z)+.02,z) for z in zs]+[(PK-.6,z) for z in zs[::-1]],1.2,"y")); sl[-1]=group([Pos(0,s*(w_(a)-.9),0)*(sl[-1]&bx(0,99,-9,9,a,b_)) for a,b_ in((229.8,231.4),(231.4,250.4),(250.4,272.4))])
    sl.append(bx(xe(222)+.02,PA+.6,s*22.4,s*23.8,215.2,217.4)+bx(xe(222)+.02,PK-1.4,s*22.4,s*23.8,217.4,226.6))
CUTB=[bx(20.,26.,*sorted((q*(27.38+(z-243.6)*.107),q*40)),z-.6,z+.6) for q in(1,-1) for z in np.arange(241.,250.5,1.)]+[bx(20.,26.,*sorted((q*29.9,q*40)),268.8,274.) for q in(1,-1)]      # where the frames bulge inwards the strip stops at them; it is drawn as pressed
seal=(group(sl)-CUTB-(bx(-60,60,-60,60,150.,206.)-shell(148.,208.,2.6)))-plate-[bx(xe(z)-3,40,s*22.,s*(yf(z)+4),z-2.6,z+2.6) for z in PF for s in(-1,1)]-[bx(xe(259.2)-3,xe(259.2)+LUG+.1,*sorted((s*25.,s*36.)),256.9,261.5) for s in(-1,1)]-[bx(XK-T1-3,XK+1.4,-23.2,23.2,ZK-.2,ZK+46.2)]
K.add("plate_seal","Soft foam strip between plate and frames","foam",seal,why="keeps warm air from going round the plate's edge")
PS=screw(2.5,4.2,"button"); FL=turned([(0,-3.9),(1.03,-3.9)]+[q for i in range(7) for q in((1.25,-3.6+.45*i),(1.03,-3.6+.45*i+.22))]+[(1.03,0),(2.2,0),(2.2,.6),(1.9,.85),(0,.85)],24)-hexa(1.5,9,.25); SC=[(f,x,y) for f in NF for x,y in LOC]; LOW=[q for q in SC if q[0] is F0 and q[1]>40]; HI=[q for q in SC if q not in LOW]
SH_=[HI[0],HI[4]]      # under these two screws lie temperature sensors instead of washers
K.add("stage_screw","Button screw M2.5 x 4.2, drive onto the plate","steel",PS,[f*Pos(x,y,-T1-.5)*Rot(180,0,0)*Rot(0,0,31*i) for i,(f,x,y) in enumerate(HI)],why="holds the drive on the plate and presses the thermal pad"); K.add("stage_washer","Washer M2.5","steel",tube(2.4,1.35,.45),[f*Pos(x,y,-T1-.5) for f,x,y in HI if (f,x,y) not in SH_])
HS_=[frame(tuple((f*Pos(x,y,-T1-.01)).m[:3,3]),(0,0,-q),(-1,0,0)) for (f,x,y),q in zip(SH_,(1,-1))]
K.add("stage_lug","Temperature sensor under a corner screw of a motor drive: ring lug with its bead","nickel",(cyl(2.7,.46)+bx(-6.,0,-1.5,1.5,0,.46))-cyl(1.35,3,-1)+(Pos(-6.4,0,1.1)*Rot(0,90,0)*Pos(0,0,-2.)*cyl(1.1,4.)&bx(-9,0,-2,2,0,3)),HS_,why="the main board's own word on how hot this drive is, even when the drive is silent")
for q,nm in zip(HS_,("ankle","knee")): port("heat_"+nm+"_drive","cooling plate","temperature sensor 10 kohm of this drive, two thin wires",(q*Pos(-8.6,0,1.1)).m[:3,3],(0,0,1) if nm=="ankle" else (0,0,-1),(0,1,0),"its own two wires, 0.6 thick, led to main_frame_heat")
K.add("stage_flat_screw","Screw M2.5 x 3.9 with a thin flat head, lower corners of the ankle's drive","steel",FL,[f*Pos(x,y,-T1-.02)*Rot(180,0,0) for f,x,y in LOW],why="a thin head, because the frames stand close behind these two corners")
# ================================================================ main computer board, behind the knee drive; it ends at z 275 so that the air can pass over it, under the pack
MBH=[(-23.7,263.4),(23.7,263.4),(-23.6,254.6),(23.6,254.6)]; MB=Board("mb","Main computer board",8.5,10.1,251.6,272.5,26.3,27.5,MBH,2.)      # narrower at the foot: it goes in past the strips on the frames' front edges

PINS={"main_knee_node":"1 5 V, 2 ground, 3 CAN high, 4 CAN low, 5 the pack's thin wire: to the knee node's J1","main_knee_angle":"knee angle sensor","main_load_cell":"load cell bridge","main_brake":"brake coil, switched by Q1 and Q2","main_feed":"1 battery plus behind its own fuse, 2 minus, 3 the pack's thin wire (pack_wire)","main_fan_left":"left fan: 12 V, ground, speed signal, speed order","main_ankle_angle":"ankle angle sensor","main_fan_right":"right fan: 12 V, ground, speed signal, speed order","main_frame_heat":"four temperature sensors with one common ground: one on each side frame, one under each motor drive","main_drives_can":"CAN to both motor drives, three wires each: 1 to 3 knee high, low, ground; 4 to 6 ankle"}
for r,nm in zip("J1 J2 J3 J5 J10 J4 J6 J7 J8 J9".split(),"knee_node knee_angle load_cell brake feed fan_left ankle_angle fan_right frame_heat drives_can".split()):
    pt,u,v,_,_=PLC.B["main"]["fix"][r]; port("main_"+nm,"main board",PINS["main_"+nm],(10.1+4.35,u,v),(1,0,0),(0,1,0),f"{pt[1]}-way, pitch {2.5 if pt in('v2','v3') else 1.25} mm, goes in along -x, before the cooling plate goes in"+("; its latch slot sits 2.6 beside the middle towards contact 3, so that it goes in one way round only and no other plug fits" if pt=="v3" else ""),net=("main",r))
MR=MB.back(3.0); holes_=group([Pos(u,v,0)*Cylinder(2.6,9) for u,v in MBH]); holes_r=holes_; DRAWN["main"]=populate("main",MB.F,MR.F,{},holes_); refs("main",MB,MR); MB.finish(group([bx(*sorted((q*24.9,q*30.)),257.2,261.,-5,5) for q in(1,-1)]))      # notches for the tray's arms
K.add("mr_print","Main computer board, rear: white printing","label",MR.F*group([q if not isinstance(q,tuple) else moved(text(q[0],q[1]),Pos(q[2],q[3],0)*Rot(0,0,q[4])) for q in MR.silk]))
# ================================================================ moulded tray: holds the main board between the two frames, above the wall
g=[]; cut=[]; TZ=259.2
WAY=[(250.,26.45),(254.5,26.91),(259.,27.34),(265.,27.89),(266.5,28.03),(268.,28.37),(269.5,28.92),(271.,29.61),(272.5,30.14),(277.,31.)]      # half of the clear width between the strips on the frames' front edges, measured on the frames: whatever goes in from the front stays .3 inside it
ENV=Pos(6,0,0)*prof([(-(w-.3),z) for z,w in WAY]+[(w-.3,z) for z,w in WAY[::-1]],60,"x"); ARM=(25.2,257.6,260.7)
for s in(-1,1):
    g+=[bx(5.2,8.45,s*20.9,s*40,251.8,257.6),bx(5.2,8.45,s*20.9,s*40,260.4,266.6),bx(5.2,8.45,s*24.4,s*40,251.8,272.5),bx(5.2,xe(TZ)+LUG,s*ARM[0],s*40,*ARM[1:])]      # the rear wall, and an arm on each side that reaches forward through a notch in the board's edge and past the frame's strip to the foot
    cut+=[X(4.9,s*u,z)*cyl(1.75,9) for u,z in((23.7,263.4),(23.6,254.6))]
    cut.append(Pos(10,0,0)*prof([(s*(yin(268.8)-1.9),268.8),(s*(yin(279.2)-1.9),279.2),(s*60,279.2),(s*60,268.8)],40,"x"))      # the covers' lugs on the frames
g+=[bx(5.2,6.4,-30,30,270.,272.5),bx(5.2,6.4,-23.4,-14.6,263.7,272.5)]      # with the tongue that carries the vibration motor
FBL=[4.,22.]; g+=[bx(5.2,11.18,y-2.2,y+2.2,272.7,276.2)+bx(8.2,11.18,y-2.2,y+2.2,272.7,276.55) for y in FBL]+[bx(5.2,6.4,y-2.2,y+2.2,272.4,273.) for y in FBL]; cut+=[X(8.4,y,274.6)*cyl(.85,4) for y in FBL]      # two legs that carry the fuse board
tray=group([q&OPEN&ENV for q in g])
for s in(-1,1): tray+=foot(TZ,s,"tray",4.4,LUG,ARM[0])-[bx(5,30,*sorted((s*20,s*27.8)),*z) for z in((250.,ARM[1]),(ARM[2],270.))]; cut.append(footcut(TZ,s))
cut+=[bx(19.7,30,*sorted((q*34.2,q*40)),256,259.) for q in(1,-1)]   # the front cover's rib at z 258 passes there
K.add("tray","Moulded tray of the main board","nylon",tray-cut,why="carries the main board between the two frames")
# two fuses where the pack's current comes in: one for the main board, one for the knee node and its charging current
XF=12.24; FH=[("main_feed_plus",1.4,1.2,"plus behind the main board's fuse: 0.34 mm2 to main_feed contact 1"),("feed_in",13.,1.7,"plus from the pack, one branch for both fuses"),("node_feed_plus",24.6,1.3,"plus behind the knee node's fuse: 0.5 mm2 to the node; the charging current comes back through it")]
K.add("fuse_pcb","Fuse board beside the pack socket","pcb",bx(11.2,12.2,0,26,276.6,282.)+[bx(11.2,12.2,y-2.2,y+2.2,273.,276.7) for y in FBL]-[X(10,y,278.)*cyl(d/2,4) for _,y,d,_ in FH]-[X(10,y,274.6)*cyl(1.1,4) for y in FBL],why="the thin feeds of main board and node must not burn when they are chafed: each has its own fuse where it leaves the pack's thick wire")
K.add("fuse_copper","Fuse board: copper and pads","pcb_gold",group([bx(12.2,XF,.35,3.9,277.,281.8),bx(12.2,XF,10.1,15.9,277.,281.8),bx(12.2,XF,22.1,25.65,277.,281.8)])-[X(10,y,278.)*cyl(d/2,4) for _,y,d,_ in FH],why="leads the current from hole to fuse")
FU=[X(XF,y,280.3) for y in(7.,19.)]
K.add("feed_fuse","Fuse 10.1 x 3.1 x 3.1: ceramic body","ceramic",box(6.3,3.,3.,.2,(0,0,.05)),FU,why="melts before the feed's wire gets hot; type not chosen: 60 V direct current or more, must break 1000 A"); K.add("feed_fuse_cap","Feed fuse: end caps","nickel",group([Pos(s*4.1,0,.02)*box(1.9,3.1,3.1,.2)-Pos(s*4.1-s*.5,0,.07)*box(1.9,3.02,3.02,.2) for s in(-1,1)]),FU,why="join the melting wire to the board")
K.add("feed_fuse_solder","Feed fuse: solder","solder",group([Pos(s*5.05,0,0)*prof([(0,.02),(s*.45,.02),(0,.9)],3.,"y") for s in(-1,1)]),FU,why="holds the fuse on the board")
for nm,y,d,w in FH: port(nm,"fuse board",w,(XF,y,278.),(1,0,0),(0,1,0),f"wire end from the front through the plated hole, {d} wide, soldered on the bench")
K.add("fuse_board_screw","Button screw M2 x 4, fuse board","steel_black",screw(2,3.6,"button"),[X(XF,y,274.6) for y in FBL],why="holds the fuse board on the tray's two legs")
CM=X(5.18,-19.,268.)*Rot(180,0,0)*Pos(0,0,.02)          # +Z: rearwards
K.add("buzz_motor","Coin vibration motor, 8 x 2.7","steel",turned([(0,0),(4.,0),(4.,2.4),(3.7,2.7),(0,2.7)],36),CM,why="tells the wearer through the frame, without light or sound")
K.add("buzz_glue","Its adhesive ring","kapton",cyl(3.8,.06,-.04),CM,why="holds it on the tray's tongue")
for k in(0,1): K.add(f"buzz_wire_{k+1}","Wire of the vibration motor","cable_black" if k else "cable_red",wire([(3.9,-15.1,268.2+.9*k),(4.2,-14.1,268.7+.8*k),(5.8,-12.6+.2*k,268.4+.7*k),(6.85,-11.4+.2*k,269.2+.7*k),(7.4,-9.-1.8*k,271.),(8.46,-9.-1.8*k,271.)],.7,.8),why="soldered to the rear of the main board")
ins=turned([(1.02,0),(1.75,0),(1.75,1.2),(1.55,1.4),(1.55,1.9),(1.75,2.1),(1.75,3.4),(1.02,3.4)],16)
K.add("insert","Brass insert M2.5","brass",ins,[X(5.0,u,z) for u,z in MBH])
bs=screw(2.5,4.4,"button"); FIX=[(10.1,u,v) for u,v in MBH]
K.add("board_screw","Button screw M2.5 x 4.4, main board","steel",bs,[X(x+.5,u,v)*Rot(0,0,17*i) for i,(x,u,v) in enumerate(FIX)]); K.add("board_washer","Washer M2.5, main board","steel",tube(2.4,1.35,.45),[X(x+.05,u,v) for x,u,v in FIX])
# ================================================================ two fans beside the knee drive, held by the frames' collars; two capacitors; a temperature sensor on each side frame
FN_=[X(0,0,0)*Pos(0,0,0)]
def fanplace(s): return frame((-27.,s*30.,394.5),(s*1.,0,0),(0,s,0))      # +Z: the way it blows, outwards
FP=[fanplace(1),fanplace(-1)*Rot(0,0,90)]                                      # the corner with the leads: in front and below on both sides
fb=box(40,40,15,3.,(0,0,-7.5))-cyl(18.9,20,-10)+cyl(11.,1.6,5.9)+tube(3.4,2.5,9.35,-3.4)+[Rot(0,0,45+90*i)*bx(10.,19.6,-1.1,1.1,5.9,7.4) for i in(1,2,3)]+Rot(0,0,45)*bx(10.,19.6,-2.7,2.7,5.9,7.5)-[Pos(a,b,-9)*cyl(1.75,20) for a in(-16,16) for b in(-16,16)]-cyl(2.2,3,5.5)-Rot(0,0,45)*bx(5.6,30,-1.9,1.9,5.,6.85)
K.add("fan_frame","Fan 40 x 40 x 15: frame with bearing tube and a channel for the leads","plastic_black",fb,FP,why="holds the rotor; the frames' collars hold it")
def blade():
    c=m3.CrossSection([ccw([(10.1,-.55),(18.3,-.55),(18.3,.55),(10.1,.55)])]); return S(c.extrude(10.6,14,46.,(1.,1.))).__class__(c.extrude(10.6,14,46.,(1.,1.)))
K.add("fan_rotor","Fan 40 x 40 x 15: rotor with seven blades","plastic_black",group([Pos(0,0,-6.6)*(cyl(10.3,12.,0)-cyl(9.7,11.,1.2))+cyl(1.45,2.05,-5.45)]+[Pos(0,0,-6.2)*Rot(0,0,360/7*i)*blade() for i in range(7)])-cyl(1.,9,-6.),FP,why="moves the air")
K.add("fan_shaft","Fan: shaft, moulded into the rotor","steel_ground",turned([(0,-6.),(1.,-6.),(1.,5.95),(.7,5.95),(.7,6.2),(1.,6.2),(1.,6.6),(0,6.6)]),FP,why="turns in two ball bearings")
K.add("fan_magnet","Fan: magnet ring of the rotor","magnet",tube(9.7,8.8,8.,-5.),FP,why="is pulled round by the coils")
K.add("fan_bearing","Fan: ball bearing 2 x 5 x 2.3, drawn whole","steel",tube(2.5,1.,2.3,0),[q*Pos(0,0,z) for q in FP for z in(3.6,-3.4)],why="carries the shaft for years")
K.add("fan_spacer","Fan: sleeve between the bearings","brass",tube(2.5,2.,4.7,-1.1),FP,why="keeps the outer rings apart")
K.add("fan_lock","Fan: slit washer in the shaft's groove","plastic_white",tube(1.8,.7,.25,5.95)-bx(0,3,-.5,.5,5,7),FP,why="keeps the rotor from coming out")
K.add("fan_cap","Fan: rubber cap over the bearing","rubber",cyl(2.2,.6,6.9),FP,why="keeps dust out")
sec=m3.CrossSection([ccw([(6.8,-3.6),(9.,-4.8),(9.,4.8),(6.8,3.6)])]); shoe=S(sec.extrude(4.))&cyl(8.45,9,-1)
core=Pos(0,0,-1.5)*group([tube(4.7,3.4,4.,0)]+[Rot(0,0,90*i)*(bx(4.5,7.2,-1.2,1.2,0,4.)+shoe) for i in range(4)])
K.add("fan_motor","Fan 40 x 40 x 15: iron core with four poles","steel_black",core,FP,why="leads the coils' field to the magnet ring")
K.add("fan_winding","Fan: four coils","copper_wire",group([Rot(0,0,90*i)*(bx(4.75,6.75,-2.5,2.5,-2.9,3.9)-bx(4,8,-1.22,1.22,-1.52,2.52)) for i in range(4)]),FP,why="turn the rotor")
K.add("fan_board","Fan: small round board","pcb",tube(8.5,3.4,.8,5.1),FP,why="carries the chip and the ends of leads and coils")
K.add("fan_chip","Fan: driver chip that feels the magnet","chip",bx(-8.2,-5.,-1.6,1.6,4.2,5.1),FP,why="switches the coils and reports the speed")
K.add("fan_pin","Fan: pin between coil and board","copper_bar",bx(-.25,.25,-.25,.25,3.9,5.1),[q*Pos(*a,0) for q in FP for a in((0,5.8),(0,-5.8),(5.8,0))],why="brings the current to the coils")
K.add("fan_solder","Fan: solder point for a lead","solder",box(1.6,.7,.12,.1),[q*Rot(0,0,45)*Pos(6.8,.9*(k-1.5),5.9) for q in FP for k in range(4)],why="the four leads begin here: 12 V, ground, speed signal, speed order")
for s,nm in((1,"left"),(-1,"right")): port("fan_"+nm,"fan "+nm,"12 V, ground, speed signal, speed order: the fan's own four leads",(-8.,s*36.,376.),(0,0,-1),(1,0,0),"leads of the fan, 26 gauge as its maker fits them, led to main_fan_"+nm+"; they begin on boards/fan_solder, side by side 0.9 apart, 6.8 from the fan axis, and run in the channel of one spoke to this corner, their middle 36.4 from the middle plane of the leg")
CQ=[frame((-22.5,32.,338.),(0,0,1),(-1,0,0)),frame((-8.,-32.,354.5),(0,0,-1),(-1,0,0))]          # lying along the frame, its wires to the front; local +y: outwards
CR=[CQ[0],CQ[1]*Rot(0,0,180)]      # both cans stand with minus below
K.add("cap_can","Capacitor 560 uF, 63 V, 13 x 25","al_black",turned([(0,.3),(5.6,.3),(6.5,.6),(6.5,2.2),(6.1,2.7),(6.5,3.2),(6.5,24.5),(6.1,25),(0,25)],40)-[Pos(v,0,-1.)*cyl(r_,1.8) for v,r_ in((-2.5,.42),(2.5,.55))]-[Pos(v,0,.8)*cyl(r_,.5) for v,r_ in((-2.5,.42),(2.5,.55))],CR,why="takes up the current of a braking motor when the battery is cut off, so that the voltage stays under what the drives bear")
K.add("cap_wire","Capacitor's two wires","nickel",group([Pos(v,0,-4.)*cyl(.4,4.5) for v in(-2.5,2.5)]),CR)
K.add("cap_stripe","Minus stripe on a capacitor","label",(cyl(6.54,8.,4.5)-cyl(6.501,12.,3.))&bx(-7,-5,-2.,2.,0.,20.),CR,why="minus is the lower wire on both sides; the wrong way round the can bursts")
for q,s in zip(CQ,(1,-1)): port("capacitor_"+("left" if s>0 else "right"),"capacitor","battery plus and minus",(q*Pos(0,0,-4.)).m[:3,3],(1,0,0),(0,0,1),"two wire ends 5 apart, the upper one plus, the lower one minus with the stripe on the can beside it, soldered to a branch of the battery wires and sleeved on the bench, 1.5 mm2 at most")
cl=cyl(7.9,8,0)-cyl(6.45,13,-1)-bx(-4.6,4.6,-12,-3.,-1,12)+((T(np.linalg.inv((CQ[0]*Pos(0,0,11.8)).m))*S(m3.Manifold.hull_points(np.array([(x,y,z) for x in np.linspace(-42.3,-34.3,7) for z in(334.4,338.,341.6) for y in(37.,L.width_at(x,z,L.FRAME[1])-.1)]))))-cyl(6.45,13,-1))      # its foot lies on the frame's pad, which leans by 17 degrees
def on_skin(x,z,s): d=.05; w=lambda a,b:L.width_at(a,b); n=np.array((-(w(x+d,z)-w(x-d,z))/2/d,s,-(w(x,z+d)-w(x,z-d))/2/d)); return frame((x,s*w(x,z),z),(0,0,1),n)      # +Z straight out of the outline
CS=on_skin(*CAN_SCREWS[0],1)*Pos(0,0,-.7); CP=CQ[0]*Pos(0,0,11.8)      # the frame's hole stands square to the skin, so the clip's hole does too
K.add("cap_clip","Clip for a capacitor","nylon",cl-T(np.linalg.inv(CP.m)@CS.m)*Pos(0,0,-9.4)*cyl(1.03,12),CP,why="holds the capacitor on the side frame")
K.add("clip_screw","Countersunk screw M2.5 x 8, left capacitor's clip, from outside","steel_black",screw(2.5,8.,"flat"),CS,why="holds the clip on the frame, under the guard")
HX,HZ=-40.,342.6; EAR=[(x,-(L.width_at(x,z,L.FRAME[1])-.03),z) for x in np.linspace(-45.5,-33.,9) for z in np.linspace(338.6,347.9,5)]      # the ear lies on the frame's pad, under the calf bridge's foot (z 348.4) and over the lands of the motor ribbons (z 336). HX,HZ: the frame's CAN_HOLE in v2/skinfix.py
cr=cyl(7.9,8,17.)-cyl(6.45,33,-1)-bx(-4.6,4.6,-12,-3.,-1,40)+((bx(0,15.9,5.6,9.15,17.,25.2)+T(np.linalg.inv(CQ[1].m))*S(m3.Manifold.hull_points(np.array(EAR+[(x,-37.6,z) for x in(-45.5,-33.) for z in(338.6,347.9)]))))-cyl(6.45,33,-1)-cyl(6.7,9,24.9))
K.add("cap_clip_right","Clip for the right capacitor, with a long ear","nylon",cr-Pos(354.5-HZ,20,-8.-HX)*Rot(90,0,0)*cyl(1.35,20),CQ[1],why="holds the capacitor on the side frame, above the knee motor's lugs")
K.add("clip_screw_in","Button screw M2.5 x 6, right capacitor's clip, from inside","steel",screw(2.5,6.,"button"),Y(HX,-37.58,HZ,1),why="holds the clip on the frame; the hole is blind, so the outer face stays whole")
YH=31.335; HP_=[frame((-19.39,s*YH,213.37),(1,0,0),(.09,-s,.128)) for s in(1,-1)]            # +Z: inwards, away from the frame
K.add("heat_lug","Temperature sensor: ring lug with its bead","nickel",(cyl(2.5,.6)+bx(-6.,0,-1.5,1.5,0,.6))-cyl(1.35,3,-1)+(Pos(-4.6,0,1.1)*Rot(0,90,0)*Pos(0,0,-2.4)*cyl(1.2,4.6)&bx(-9,0,-2,2,0,3)),HP_,why="tells the main board how warm this side frame is, which nobody else in the leg can")
K.add("heat_screw","Button screw M2.5 x 3, temperature sensor","steel",screw(2.5,3.,"button"),[q*Pos(0,0,.62)*Rot(0,0,0) for q in HP_])
for q,nm in zip(HP_,("left","right")): port("heat_"+nm,"frame","temperature sensor 10 kohm of this side frame, two thin wires",(q*Pos(-7.2,0,1.1)).m[:3,3],(-1,0,0),(0,0,1),"its own two wires, 0.6 thick, led to main_frame_heat")
# ================================================================ the pack's socket: on ring_mid's shelf, under the pack's foot (which is cut out for it), two blades forward; dead while the pack is out
BY,BZ=18.,285.8; BP=(22.,14.); BX0,BX1,BXT=3.9,7.0,12.4
b=bx(.2,BX1,BY-8.,BY+8.,BZ+1.2,BZ+4.7,.3)+bx(BX0,BX1,BY-8.,BY+8.,BZ,BZ+4.7,.3)-[bx(-1,BX1+1,y-1.5,y+1.5,BZ+3.2,BZ+4.) for y in BP]-bx(-1,BX1+1,BY-1.6,BY+1.6,BZ+3.2,BZ+4.)-Pos(1.5,BY,BZ-1)*cyl(.82,4.25)-[Pos(2.,y,BZ-1)*cyl(1.76,4.25) for y in BP]-Pos(5.1,BY,BZ-1)*cyl(1.05,9)-Pos(5.1,BY,BZ+1.2)*cyl(2.,9)+[Pos(5.2,BY+s*7.,BZ-2)*cyl(.95,2.3) for s in(-1,1)]
K.add("bat_body","Pack socket: housing with two pins","plastic_black",b,why="the pack plugs itself in as it slides home")
K.add("bat_blade","Pack socket: blade 3 x 0.8 with a wire barrel under it","copper_bar",bx(.5,BXT-.6,-1.5,1.5,BZ+3.2,BZ+4.)+X(BXT-.6,0,BZ+3.6)*cone(.4,.2,.6)+Pos(2.,0,BZ-2.6)*tube(1.75,1.2,5.8),[Pos(0,y,0) for y in BP],why="carries the battery's current into the leg")
K.add("bat_key","Pack socket: third blade for the pack's thin wire, 1.5 shorter than the two others","copper_bar",bx(.9,BXT-2.1,-.7,.7,BZ+3.2,BZ+4.)+bx(3.2,7.,-1.5,1.5,BZ+3.2,BZ+4.)-Pos(5.1,0,BZ)*cyl(.85,9)+X(BXT-2.1,0,BZ+3.6)*cone(.4,.2,.6)+Pos(1.5,0,BZ-1.7)*tube(.8,.45,4.9),Pos(0,BY,0),why="carries 3 V and a few words between pack and main board, and the key's wake-up; meets last and parts first; the hole lets the hex key through to the socket's screw")
K.add("bat_screw","Button screw M2 x 4, pack socket, held captive under the third blade","steel_black",screw(2,3.6,"button"),Pos(5.1,BY,BZ+1.2))
port("pack_wire","pack socket","the pack's thin wire: 3 V in use, up to 54 V in a fault",(1.5,BY,BZ-1.7),(0,0,-1),(0,1,0),"wire 0.6 outside, pushed into the small barrel from below and crimped")
for y,nm in zip(BP,"+-"): port("pack_"+("plus" if nm=="+" else "minus"),"pack socket","battery "+nm,(2.,y,BZ-2.6),(0,0,-1),(0,1,0),"wire up to 2.5 mm2 pushed into the barrel from below and crimped before the socket is screwed down, sleeve")
# ================================================================ knee node: moulded shell, power board behind, fuse, charge socket; every plug goes in from the front
KN=Board("kn","Knee sensor and power board",20.4,22.,438.6,464.,29.4,29.4,[(-15.2,441.6),(26.2,441.8),(-18.9,461.3),(19.4,461.3)]); LIP=[(q*25.7,q*32.,462.2,466.) for q in(1,-1)]      # upper corners cut off: the frames' own inner corner stands there at x 27 to 30, where the node passes on its way in
LK=[(s*6.5+a,443.+b) for s in(-1,1) for a in(-2.,0.,2.) for b in(-1.,1.)]; LB=[(s*6.5-3.4,s*6.5+3.4,440.6,445.4) for s in(-1,1)]      # the two pin rows that join the node's boards: 6 pins each, pitch 2
KN.occ+=LB+[(-10.2,10.2,444.8,465.2)]      # the node's top stays under z 464.1: it goes in from the front under the lip of the knee's stop arch, 464.4
for nm,pt,u,v,w,t in(("node_trunk","v5",-24.6,456.4,"1 5 V, 2 ground, 3 CAN high, 4 CAN low, 5 the pack's thin wire: from the main board","J1"),("node_supply","vp2",-24.6,445.7,"battery + and -, also carries the charging current","J3"),("node_thigh","v4",24.6,455.,"thigh cable","J2")): port(nm,"knee node",w,(22+4.35,u,v),(1,0,0),(0,0,1),f"{pt[-1]}-way, pitch {3.9 if pt=='vp2' else 1.25} mm, goes in along -x",net=("node",t))
port("node_key","knee node","film tail of the power key, 4 contacts, pitch 1, 4.4 wide, 0.3 thick",(22.8,13.6,462.5),(0,0,1),(0,1,0),"the bare tail: comes over the top edge and goes down into the socket, 2 deep, then the latch is turned down. The film's tail now ends at y 6, z 462.8 on the panel's inside (covers.py). The socket cannot stand at y 6: the charge socket's flange, 9.8 in radius about z 455, fills that place; 13.6 is as near as it goes. So the film needs a side step of 7.6 to +y in its cut shape and 60 of free length past z 462.8, which folds behind the panel; mated by hand before the front cover closes"); KN.name("KNEE NODE",0,440.1,.8)
NB=KN.back(3.); nx_=group([Pos(0,455,0)*Cylinder(8.2,9)]+[Pos(u,v,0)*Cylinder(.42,9) for u,v in LK]); DRAWN["node"]=populate("node",KN.F,NB.F,{},group([nx_]+[Pos(u,v,0)*Cylinder(2.6,9) for u,v in KN.holes])); refs("node",KN,NB); KN.finish(group([Pos(0,455,0)*Cylinder(8.2,9)]+[Pos(u,v,0)*Cylinder(.42,9) for u,v in LK]+[bx(*sorted(q[:2]),q[2],q[3],-5,5) for q in LIP]))
HK=KN.holes; TK=[440.5,455.6]
kt=X(8.2,0,451.2)*(box(60,25.8,12.2,3,(0,0,0),0,.6)-box(57,22.8,20,2.,(0,0,1.4)))
kt=[kt]+[X(8.2,u,v)*cyl(2.7,12.2) for u,v in HK]+[bx(8.3,11.9,u-.6,u+.6,440,462.4) for u in(-10,10)]+[X(9.5,u,454)*cyl(2.8,2.5) for u in(-23,23)]; kc=[X(12,u,v)*cyl(1.75,9.5) for u,v in HK]+[X(8.,u,454)*cyl(1.75,9) for u in(-23,23)]+[bx(14,30,-9,9,436,441)]
for s in(-1,1):
    for z in TK: kt+=[bx(12.5,xe(z)+LUG,s*31.,s*34.6,z-2.2,z+2.2),bx(12.5,20.4,s*29.6,s*34.6,z-2.2,z+2.2),foot(z,s,"knee node",4.4,LUG,34.)]; kc.append(footcut(z,s))
    kt+=[bx(14.,18.,s*29.6,s*32.,TK[0],TK[1])]
kc+=[bx(19.3,26.,*sorted((q*30.4,q*40.5)),458.8,465.) for q in(1,-1)]   # the frames' ledge for the knee stop's load passes there
kc+=[bx(5.,24.,*sorted(q[:2]),q[2],q[3]) for q in LIP]; kc.append(X(12.6,0,455)*cyl(8.1,12))      # room for the charge socket's barrel
K.add("node_shell","Knee node: moulded shell with arms","nylon",group(kt)-kc,why="holds the knee node between the two frames")
K.add("node_insert","Knee node: brass insert M2.5","brass",ins,[X(16.9,u,v) for u,v in HK]+[X(8.55,u,454) for u in(-23,23)])
KP=Board("kp","Knee power board",12.05,13.25,440.2,462.2,28.2,28.2,[(-23,454),(23,454)],2.); KP.wall=6.8; KP.occ+=LB+[(-8.4,8.4,446.6,463.4)]+[(u-3.4,u+3.4,v-3.4,v+3.4) for u,v in HK]
CP=[(3.4*cos(radians(45+90*i)),3.4*sin(radians(45+90*i))) for i in range(4)]; px_=group([Pos(u,v,0)*Cylinder(2.9,9) for u,v in HK]+[Pos(a,455+b,0)*Cylinder(.6,9) for a,b in CP]+[Pos(u,v,0)*Cylinder(.42,9) for u,v in LK]); DRAWN["power"]=populate("power",KP.F,KP.back(1.).F,{},group([px_]+[Pos(u,v,0)*Cylinder(2.6,9) for u,v in KP.holes])); refs("power",KP,None); KP.finish(group([Pos(u,v,0)*Cylinder(2.9,9) for u,v in HK]+[Pos(a,455+b,0)*Cylinder(.6,9) for a,b in CP]+[Pos(u,v,0)*Cylinder(.42,9) for u,v in LK]))
tl=turned([(0,0),(.85,0),(.45,.55),(0,.6)],14); sq=lambda w,x0,x1: bx(x0,x1,-w/2,w/2,-w/2,w/2); at_=lambda u,v: Pos(0,u,v)
K.add("link_head","Pin row between the node's boards: foot","plastic_black",bx(13.25,14.7,-3.,3.,-2.,2.)-[at_(a,b)*sq(.5,10,20) for a in(-2.,0.,2.) for b in(-1.,1.)],[Pos(0,s*6.5,443.) for s in(-1,1)],why="spaces the pins")
K.add("link_pin","Pin row between the node's boards: pin","pcb_gold",sq(.5,11.6,19.6),[at_(u,v) for u,v in LK],why="carries charging current and signals from the power board to the front board: left block: three pins battery plus, three signals; right block: four pins ground, two signals")
K.add("link_body","Socket for the pin row: housing","plastic_black",bx(15.4,20.4,-3.,3.,-2.,2.)-[at_(a,b)*(sq(.5,10,17.)+sq(.94,16.,21.)) for a in(-2.,0.,2.) for b in(-1.,1.)],[Pos(0,s*6.5,443.) for s in(-1,1)],why="guides the pins as the front board goes on")
K.add("link_contact","Socket for the pin row: contact","copper_bar",sq(.9,16.,20.4)-sq(.5,15.,20.)+sq(.5,20.3,22.45),[at_(u,v) for u,v in LK],why="grips its pin on four sides")
K.add("link_solder","Solder on a pin or contact between the node's boards","solder",tl-bx(-.25,.25,-.25,.25,-1,1),[X(22.,u,v) for u,v in LK]+[X(12.05,u,v)*Rot(0,180,0) for u,v in LK],why="joins it to its board")
K.add("node_screw2","Button screw M2.5, power board","steel",screw(2.5,4.,"button"),[X(13.3,u,454) for u in(-23,23)])
K.add("node_screw","Button screw M2.5 x 5, knee sensor and power board","steel",screw(2.5,4.9,"button"),[X(22.02,u,v) for u,v in HK],why="holds the board on the node's four posts")
fu=lambda r0,r1,a,b: X(13.25,-14.4,451.2)*(Pos(0,0,2.7)*Rot(-90,0,0)*tube(r0,r1,b-a,a)); K.add("fuse_glass","Charge fuse: glass","glass",fu(1.75,1.35,.6,7.6)); K.add("fuse_cap","Charge fuse: end cap","nickel",tube(2.,1.76,1.5,0)+tube(1.8,.24,.25,0),[X(13.25,-14.4,451.2)*Pos(0,0,2.7)*Rot(-90,0,0),X(13.25,-14.4,459.4)*Pos(0,0,2.7)*Rot(90,0,0)]); K.add("fuse_wire","Charge fuse: element","copper_wire",fu(.22,.02,.0,8.2)); K.add("fuse_clip","Charge fuse: spring clips","brass",group([X(13.25,-14.4,451.2+v)*(box(4.8,1.1,4.2,.2,(0,0,.05))-Pos(0,1.,2.7)*Rot(90,0,0)*cyl(2.02,2)-bx(-.8,.8,-2,2,2.7,9)) for v in(.75,7.45)]),why="blows if the charging current runs wild"); K.add("fuse_solder","Solder under the fuse clips","solder",box(4.9,1.2,.05),[X(13.25,-14.4,451.2+v) for v in(.75,7.45)])
XC=13.3; ch=turned([(6.15,0),(7.9,0),(7.9,8.72),(9.8,8.72),(9.8,10.6),(7.6,10.6),(7.6,22.2),(7.2,22.7),(6.15,22.7)])
K.add("charge_body","Charge socket: barrel with flange","al_black",X(XC,0,455)*ch-bx(0,60,-20,20,464.1,470.),why="the charging plug goes in here"); K.add("charge_face","Charge socket: insulator","plastic_black",X(XC,0,455)*(cyl(6.13,18.,0)-cyl(1.72,.6,17.45)-[Pos(a,b,-1)*cyl(.97,30) for a,b in CP])+X(XC,0,455)*bx(5.1,6.13,-.8,.8,17.9,22.),why="holds the four pins apart; its rib lets the charging plug in only one way round, so plus cannot meet minus")
K.add("charge_pin","Charge socket: sprung pin, soldered into the power board","pcb_gold",turned([(0,-2.4),(.5,-2.4),(.5,0),(.95,0),(.95,18.4),(.6,18.5),(.6,19.8),(.35,20.2),(0,20.2)]),[X(XC,0,455)*Pos(a,b,0) for a,b in CP]); K.add("charge_solder","Solder on a charge pin","solder",turned([(.5,-1.27),(1.2,-1.27),(.7,-1.7),(.5,-2.2)],14),[X(XC,0,455)*Pos(a,b,0) for a,b in CP])
K.add("charge_magnet","Charge socket: centre magnet","magnet",X(XC,0,455)*cyl(1.7,.5,17.46)); K.add("charge_ring","Charge socket: orange locating ring","rubber_orange",X(XC,0,455)*tube(8.3,7.6,2.,20.),why="shows the hand where the plug goes")
# ================================================================ feet, ports, end
fs=S((cone(1.0,1.7,.7,-.7)+cyl(1.7,.05,0)).m)+cyl(.95,3.6,-3.95)-hexa(1.3,9,-.6)
K.add("edge_screw","Countersunk screw M2 x 4, thin head, into a frame's front edge","steel_black",fs,[X(x+LUG-.05,y,z) for w,x,y,z in FOOT])
for i,p in KD.items():
    if PL[i]: K.add(i,*p,PL[i])
K.done()
json.dump(DRAWN,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"drawn-boards.json"),"w"),indent=0)
json.dump(dict(units="mm, leg coordinates: x forward, y left, z up. at: middle of the mouth, or for a stud its top face; out: which way the plug leaves; wide: the line along which its ways lie",ports=PORT,
    frame_holes=[dict(for_=w,thread="M2, 3.6 deep",at=[round(x,2),round(y,2),round(z,2)],along=[-1,0,0]) for w,x,y,z in FOOT]+[dict(for_="pack socket",thread="M2, 3 deep",at=[5.1,BY,BZ],along=[0,0,-1],note="flat shelf top at z 285.8, x 3.9 to 7.5, y 9.5 to 26.3; behind x 3.8 the shelf stays open between y 11.5 and 24.5 down to z 270 for the two barrels and their wires"),dict(for_="pack socket",hole="2.0 round, 2 deep",at=[5.2,BY-7.,BZ],along=[0,0,-1]),dict(for_="pack socket",hole="2.0 round, 2 deep",at=[5.2,BY+7.,BZ],along=[0,0,-1])]),open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"ports-boards.json"),"w"),indent=1)
import sizes; sizes.check("boards")
