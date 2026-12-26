"""What both drives share: a fast solid kernel (closed meshes, manifold3d), small parts, and the motor. Owner: the drives. Used by kdrive.py and adrive.py; on its own it makes nothing."""
from kit import *
# ---- a fast solid kernel for this module: the same names as the kit's, but built on closed meshes (manifold3d), so that a boolean takes milliseconds
import kit, manifold3d as m3
class G:
    def __init__(s,m): s.m=m
    def __add__(s,o): return G(s.m+o.m)
    def __sub__(s,o): return s.cut(*o) if isinstance(o,(list,tuple)) else G(s.m-o.m)
    def __and__(s,o): return G(s.m^o.m)
    def cut(s,*l): return G(m3.Manifold.batch_boolean([s.m]+[q.m for q in l],m3.OpType.Subtract)) if l else s
    def fuse(s,*l): return G(m3.Manifold.batch_boolean([s.m]+[q.m for q in l],m3.OpType.Add)) if l else s
    def at(s,loc): return G(s.m.transform(np.array(kit.mat34(loc)).reshape(3,4)))
    def bounding_box(s): b=s.m.bounding_box(); s.diagonal=float(np.linalg.norm(np.array(b[3:])-np.array(b[:3]))); return s
    def solids(s): return s.m.decompose()
    volume=property(lambda s:s.m.volume()); is_valid=property(lambda s:s.m.status()==m3.Error.NoError and s.m.volume()>0)
    def vnf(s,crease=36.):
        M=s.m.to_mesh(); V=np.asarray(M.vert_properties)[:,:3].astype(float); F=np.asarray(M.tri_verts).astype(int); E1=V[F[:,1]]-V[F[:,0]]; E2=V[F[:,2]]-V[F[:,0]]; n=np.cross(E1,E2); A=np.linalg.norm(n,axis=1); k=A>1e-9; F,n,A=F[k],n[k],A[k]; u=n/A[:,None]
        c=F.ravel(); f=np.repeat(np.arange(len(F)),3); P=V[F]; ang=np.stack([np.arccos(np.clip(np.einsum("ij,ij->i",(a:=P[:,(i+1)%3]-P[:,i])/np.maximum(np.linalg.norm(a,axis=1),1e-12)[:,None],(b:=P[:,(i+2)%3]-P[:,i])/np.maximum(np.linalg.norm(b,axis=1),1e-12)[:,None]),-1,1)) for i in range(3)],1).ravel()
        o=np.argsort(c,kind="stable"); cs=c[o]; st=np.flatnonzero(np.r_[True,cs[1:]!=cs[:-1]]); ln=np.diff(np.r_[st,len(cs)]); L_=np.repeat(ln,ln); S_=np.repeat(st,ln); i=np.repeat(np.arange(len(cs)),L_); j=np.repeat(S_,L_)+(np.arange(len(i))-np.repeat(np.cumsum(L_)-L_,L_))
        fi,fj=f[o][i],f[o][j]; w=(np.einsum("ij,ij->i",u[fi],u[fj])>cos(radians(crease)))*ang[o][j]; N=np.stack([np.bincount(i,w*u[fj,q],len(cs)) for q in range(3)],1); N/=np.maximum(np.linalg.norm(N,axis=1),1e-12)[:,None]; NN=np.empty_like(N); NN[o]=N
        K_=np.concatenate([V[c],np.round(NN,3)],1).astype("f4"); U,inv=np.unique(K_,axis=0,return_inverse=True); return U[:,:3].copy(),U[:,3:].copy(),inv.reshape(-1,3).astype("i4")
_mesh=kit.mesh; kit.mesh=lambda s,t,a: s.vnf() if isinstance(s,G) else _mesh(s,t,a)
_mul=Location.__mul__
def mul(s,o): return o.at(s) if isinstance(o,G) else _mul(s,o)
for q in {Location,Pos,Rot,Rotation}: q.__mul__=mul
def seg(r): return int(min(128,max(16,4*ceil(pi/acos(1-min(.5,.018/max(r,.05)))/4))))
CS=m3.CrossSection
def flat(pts): a=sum(p[0]*q[1]-q[0]*p[1] for p,q in zip(pts,pts[1:]+pts[:1])); return CS([[tuple(map(float,p)) for p in (pts if a>0 else pts[::-1])]])
def poly(pts,h,z=0): return G(flat(list(pts)).extrude(h).translate((0,0,z)))
def turned(pts): return G(flat([tuple(p) for p in pts]).revolve(seg(max(p[0] for p in pts))))
def cyl(r,h,z=0): return G(m3.Manifold.cylinder(h,r,r,seg(r)).translate((0,0,z)))
def tube(ro,ri,h,z=0): return G((CS.circle(ro,seg(ro))-CS.circle(ri,seg(ro))).extrude(h).translate((0,0,z)))
def prism(n,R,h,z=0,turn=0): return poly([(R*cos(2*pi*i/n+radians(turn)),R*sin(2*pi*i/n+radians(turn))) for i in range(n)],h,z)
def rrect(x,y,r): r=min(r,min(x,y)/2-.01); return CS.square((x-2*r,y-2*r),True).offset(r,m3.JoinType.Round,2.,24) if r>0 else CS.square((x,y),True)
def box(x,y,z,r=0,at=(0,0,0)): return G(rrect(x,y,r).extrude(z).translate(tuple(map(float,at))))
def block(x,y,z,c=.15):
    """a small box with broken edges, standing on z=0"""
    return G(m3.Manifold.batch_hull([CS.square((x-2*c,y-2*c),True).extrude(z),CS.square((x,y),True).extrude(z-2*c).translate((0,0,c))]))
def Box(x,y,z): return G(m3.Manifold.cube((x,y,z),True))
def Cylinder(r,h): return cyl(r,h,-h/2)
def Sphere(r): return G(m3.Manifold.sphere(r,28))
def Torus(R_,r,n=0): return G(CS.circle(r,max(14,4*int(5*r))).translate((R_,0)).revolve(n or seg(R_)))
def chamfcyl(r,h,c,z=0): return turned([(0,z),(r-c,z),(r,z+c),(r,z+h-c),(r-c,z+h),(0,z+h)])
def ctube(ro,ri,h,z=0,c=.3): return turned([(ri+c,z),(ro-c,z),(ro,z+c),(ro,z+h-c),(ro-c,z+h),(ri+c,z+h),(ri,z+h-c),(ri,z+c)])
def run(points,r,n=10,closed=False,sec=None):
    """a round wire of radius r (or the closed section sec, a list of (u,v)) along points"""
    P=np.array(points,float); P=P[np.r_[True,np.linalg.norm(np.diff(P,axis=0),axis=1)>1e-6]]; m=len(P); T=(np.roll(P,-1,0)-np.roll(P,1,0)) if closed else np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]
    u=np.cross(T[0],(0,0,1) if abs(T[0][2])<.9 else (1,0,0)); u/=np.linalg.norm(u); U=[u]
    for i in range(1,m): u=u-T[i]*(u@T[i]); u/=np.linalg.norm(u); U.append(u)
    U=np.array(U); W=np.cross(T,U)
    if closed:
        e=U[-1]-T[0]*(U[-1]@T[0]); a=atan2(e@W[0],e@U[0]); t=-a*np.arange(m)/m; U,W=U*np.cos(t)[:,None]+W*np.sin(t)[:,None],W*np.cos(t)[:,None]-U*np.sin(t)[:,None]
    S=np.array(sec) if sec else np.array([(r*cos(2*pi*k/n),r*sin(2*pi*k/n)) for k in range(n)]); n=len(S); V=(P[:,None]+U[:,None]*S[None,:,:1]+W[:,None]*S[None,:,1:]).reshape(-1,3); F=[]
    for i in range(m if closed else m-1):
        for k in range(n): a,b,c,d=i*n+k,i*n+(k+1)%n,(i+1)%m*n+(k+1)%n,(i+1)%m*n+k; F+=[(a,b,c),(a,c,d)]
    if not closed: V=np.concatenate([V,P[:1],P[-1:]]); F+=[(m*n,(k+1)%n,k) for k in range(n)]+[(m*n+1,(m-1)*n+k,(m-1)*n+(k+1)%n) for k in range(n)]
    g=G(m3.Manifold(m3.Mesh(V.astype("f4"),np.array(F,"u4")))); assert g.m.status()==m3.Error.NoError,g.m.status(); return g if g.volume>0 else G(m3.Manifold(m3.Mesh(V.astype("f4"),np.array(F,"u4")[:,::-1].copy())))
def spl(pts,n=40):
    """points on a smooth curve through pts (centripetal)"""
    P=np.array(pts,float); P=np.vstack([2*P[0]-P[1],P,2*P[-1]-P[-2]]); o=[]
    for i in range(1,len(P)-2):
        p0,p1,p2,p3=P[i-1:i+3]; t0=0; t1=t0+np.linalg.norm(p1-p0)**.5; t2=t1+np.linalg.norm(p2-p1)**.5; t3=t2+np.linalg.norm(p3-p2)**.5; k=max(3,int(n/(len(P)-3)))
        for t in np.linspace(t1,t2,k,endpoint=False):
            a=(t1-t)/(t1-t0)*p0+(t-t0)/(t1-t0)*p1; b=(t2-t)/(t2-t1)*p1+(t-t1)/(t2-t1)*p2; c=(t3-t)/(t3-t2)*p2+(t-t2)/(t3-t2)*p3; d=(t2-t)/(t2-t0)*a+(t-t0)/(t2-t0)*b; e=(t3-t)/(t3-t1)*b+(t-t1)/(t3-t1)*c; o.append((t2-t)/(t2-t1)*d+(t-t1)/(t2-t1)*e)
    return np.array(o+[P[-2]])
def helix(r,pitch,z0,z1,a0=0.,n=36): N=int((z1-z0)/pitch*n)+1; return [(r*cos(a0+2*pi*i/n*1.),r*sin(a0+2*pi*i/n),z0+pitch*i/n) for i in range(N+1)]
def coil(r,wire,length,turns):
    N=int(turns*20); return run([(r*cos(2*pi*i/20),r*sin(2*pi*i/20),wire/2+(length-wire)*(i/N)) for i in range(N+1)],wire/2,8)
def screw(d,l,kind="cap",thread=True):
    D,H,x=HEAD[d]; h6=lambda s,z:prism(6,x*s/sqrt(3),H*2,z)
    if kind=="cap": h=chamfcyl(D/2,H+.02,.12*d**.5,-.02)-h6(1,H*.45)
    elif kind=="button": h=turned([(0,-.02),(D*.475,-.02),(D*.475,H*.12),(D*.42,H*.3),(D*.33,H*.46),(D*.18,H*.55),(0,H*.57)])-h6(.8,H*.16)
    elif kind=="flat": h=turned([(0,0),(D*.5,0),(D*.5,-.15*d**.5),(d/2,-(D-d)/2-.1),(0,-(D-d)/2-.1)])-h6(.8,-.6*((D-d)/2+.1))
    else: return chamfcyl(d/2,l,.1*d,-l)-h6(.7,-l*.5)
    r=d/2; pitch={1.6:.35,2:.4,2.5:.45,3:.5,4:.7,5:.8,6:1,8:1.25}[d]; q0=-.01 if kind!="flat" else -.62*((D-d)/2+.1); top=min(-max(l-2.5*d-4,l*.15),q0-.01); z=top; p=[(0,q0),(r,q0),(r,top)]      # a flat head keeps its socket open
    while z-pitch>-l+.3: p+=[(r-.55*pitch,z-pitch*.5),(r,z-pitch)]; z-=pitch
    return h+turned(p+[(r-.5*pitch,-l),(0,-l)])
def bearing(od,id,w):
    m=(od+id)/4; b=(od-id)*.30; n=int(168/(2*degrees(asin(b/2/m))))+1       # as many as go in past the shoulders with the inner ring pushed aside (analysis/leg2/conrad.py)
    g=Torus(m,b*.52); o=ctube(od/2,m+b*.30,w,-w/2,.25)-g; i=ctube(m-b*.30,id/2,w,-w/2,.2)-g
    return [("outer ring","steel_ground",o,[Pos()]),("inner ring","steel_ground",i,[Pos()]),("ball","steel_ground",Sphere(b/2),ring(n,m)),("cage","brass",tube(m+b*.16,m-b*.16,b*.52,.01).cut(*[q*Sphere(b/2+.05) for q in ring(n,m)]),[Pos(),Rot(180,0,0)]),("shield","steel",tube(m+b*.30,m-b*.24,.25),[Pos(0,0,w/2-.5),Pos(0,0,-w/2+.25)])]
def ballscrew(d,lead,l,r0,rg): return chamfcyl(d/2,l,.5)-run(helix(r0,lead,.25*lead-lead,l+lead),rg,16)      # r0: circle of the balls middles, rg: radius of the groove
import glob,importlib.util
_f=importlib.util.find_spec("matplotlib"); FONT=os.path.join(os.path.dirname(_f.origin),"mpl-data/fonts/ttf/DejaVuSans-Bold.ttf") if _f else None
def text(t,size,h=1.):
    """raised letters lying on z=0"""
    out=[]
    for f in (Text(t,size,font_path=FONT) if FONT else Text(t,size)).faces():
        w=lambda e:[(p.X,p.Y) for p in (e.position_at(i/60) for i in range(60))]; c=flat(w(f.outer_wire()))
        for q in f.inner_wires(): c=c-flat(w(q))
        out.append(G(c.extrude(h)))
    return out
def engrave(s,t,size,at,depth=.2): return s.cut(*[at*Pos(0,0,-depth)*q for q in text(t,size,depth+1)])
def R(a): return Rot(0,0,a)
def X(a,s,r=0.): return R(a)*Pos(r,0,s)*Rot(0,90,0)                  # a place at angle a, station s, radius r, with +Z pointing outwards
def greased_sleeve(l,s,front):
    """the ball bearing's sleeve, with a way for grease: a groove round it under the housing's hole at station s, three slots from there to the gap between the two bearings"""
    b=ctube(13,11.02,l,front,.2); g=front if s<front+l/2 else front+l; z0,z1=min(s-.45,g),max(s+.45,g)
    return b.cut(tube(14,12.4,.9,s-.45),*[R(120*i)*Pos(13.,0,0)*box(1.2,1.4,z1-z0,at=(0,0,z0)) for i in range(3)])
def sector(r0,r1,ang,h,z=0):
    k=lambda r:[(r*cos(a),r*sin(a)) for a in [radians(ang/2)*t/5 for t in range(-5,6)]]; return poly(k(r0)[::-1]+k(r1),h,z)
def grommet(l,w,holes,rh,q=.2): g=G(rrect(l+1.7,w+1.7,(l+1.7)/2-.05).extrude(.9)).fuse(G(rrect(l+2*q,w+2*q,l/2+q-.02).extrude(1.9).translate((0,0,-1.9)))); return g.cut(*[Pos(0,v,-3)*cyl(rh,6) for v in holes])
# ================================================================== the motor, the same in both drives; its middle at z=0
# The motor is TQ ILM50x14. From its drawing 312569 (https://www.tq-group.com/filedownloads/files/products/robodrive/drawing/drawing_ilm50x14_rev.0101.pdf): stator d 50, bore 36.3; rotor d 35.8, bore 30 H7, 16.1 long.
# From its data sheet: 10 pole pairs, so 20 magnets. 18 teeth, the turns, the magnets' thickness and everything inside are assumed. The real stator is cast in resin; here the resin is left out so that the copper can be seen.
NL=28; NS=18
P2=lambda r,a:(r*cos(radians(a)),r*sin(radians(a)))
def lam2():
    c=lambda r:CS.circle(r,144); f=c(25)-c(22.9); t=flat([(18.6,-1.65),(23.1,-1.65),(23.1,1.65),(18.6,1.65)])+flat([P2(18.15,a) for a in(-8.4,-5,0,5,8.4)]+[P2(18.6,8.4),(19.1,1.65),(19.1,-1.65),P2(18.6,-8.4)])
    for i in range(NS): f=f+t.rotate(360/NS*i)
    for i in range(NS): f=f-CS.circle(.5,12).translate(P2(25,360/NS*(i+.5)))
    return f
def lam(): return G(lam2().extrude(.42))
def liner():
    a=180/NS; s=CS.circle(22.86,144)-CS.circle(19.14,96); s=s^flat([(0,0),P2(40,-a+.01),P2(40,a-.01)]); s=s-flat([(10,-1.67),(30,-1.67),(30,1.67),(10,1.67)]).rotate(a)-flat([(10,-1.67),(30,-1.67),(30,1.67),(10,1.67)]).rotate(-a)
    c=s-s.offset(-.2,m3.JoinType.Miter,3.)-CS.square((1.,1.6),True).translate((19.14,0)); return G(c.extrude(14.4).translate((0,0,-7.2)))
def winding(d=.5):
    """one wire, 18 turns in three layers, wound as a hand would wind it: the crossings lie in the end turns"""
    p=d+.02; P=[]; h=7.23
    for j,(n,u0) in enumerate(((6,19.46),(6,19.72),(6,19.98))):
        w=1.65+.24+d/2+j*p*.88; H=1.75+j*p; s=-p if j==1 else p
        for k in range(n):
            u=u0+(n-1-k)*p if j==1 else u0+k*p
            P+=[(u,w,z) for z in(-h,0,h)]+[(u+s/2*a/10,w*cos(pi*a/10),h+H*sin(pi*a/10)) for a in range(1,10)]+[(u+s/2,-w,z) for z in(h,0,-h)]
            if not(j==2 and k==n-1): P+=[(u+s/2+s/2*a/10,-w*cos(pi*a/10),-h-H*sin(pi*a/10)) for a in range(1,10)]
    return run(P,d/2,8)
def lace(r,s0,up): return run([(r*cos(t),r*sin(t),s0+up*(.6*cos(NS*t))) for t in [2*pi*i/144 for i in range(144)]],.32,7,closed=True)
def bus(a0,a1): return run([(20.2*cos(radians(a)),20.2*sin(radians(a)),-11.93) for a in np.linspace(a0,a1,40+int(a1-a0)//5)],.62,10)
def hullof(g,grow=.03): return G(m3.Manifold.batch_hull([g.m]).scale((1.004,1.01,1.004)))
def resin(links,free,ro_links,ro_free,other):
    """the casting resin round the end turns, from the middle of the motor `links` down on the side of the links and `free` up on the other. Hollows are left where coils, cord and joints lie; the wires are soaked with it, which is not drawn"""
    b=tube(ro_links,18.2,links-7.03,-links)+tube(ro_free,18.2,free-7.03,7.03); c=hullof(winding())
    return b.cut(*[R(360/NS*i)*c for i in range(NS)],tube(22.9,18.1,14.5,-7.25),*other)
def motor(add,zc,splices,sensor,flip=False):
    """stator and the magnets; zc: station of the middle. splices: angles; sensor: angle and side (-1 where the links lie). flip: links towards +z, angles then count the other way. Returns what the resin goes round, in the motor's own axes"""
    P_=Pos(0,0,zc)*Rot(180 if flip else 0,0,0)
    add("lamination","Stator lamination 0.45","laminations",lambda:lam(),[Pos(0,0,zc-7+.5*i) for i in range(NL)],tol=.03)
    add("slot_liner","Slot liner, aramid paper","kapton",lambda:liner(),[P_*R(360/NS*(i+.5)) for i in range(NS)])
    add("coil","Stator coil, 18 turns of enamelled wire","copper_wire",lambda:winding(),[P_*R(360/NS*i) for i in range(NS)],tol=.03)
    L_=[lace(r,s0,u) for r in(19.9,22.1) for s0,u in((10.24,1),(-10.24,-1))]; KN=Sphere(.62)&Box(1.3,1.0,.9); KP=[R(360/NS*i)*Pos(r,0,s) for i in range(NS) for r in(19.9,22.1) for s in(10.99,-10.99)]
    add("lacing","End-turn lacing cord","nylon",lambda:L_,[P_]); add("lace_knot","Lacing knot","nylon",lambda:KN,[P_*q for q in KP])
    BA=[Pos()]; BU=bus(8,352); add("star_ring","Star ring: joins the far ends of the three phases, sleeved","heatshrink",lambda:BU,[P_*q for q in BA])
    SP_=chamfcyl(.95,3.6,.2); SA=[R(d)*Pos(21.5,0,-12.76)*Rot(90,0,0)*Pos(0,0,-1.8) for d in splices]; add("splice","Crimp splice, coil to phase lead","copper_bar",lambda:SP_,[P_*q for q in SA])
    TH=block(3,2,1.4,.3); TA=R(sensor[0])*Pos(22.1,0,-12.88 if sensor[1]<0 else 10.35)*R(90); add("thermistor","Winding temperature sensor, NTC 47 kohm at 25 C, beta 4050","plastic_black",lambda:TH,[P_*TA])
    add("magnet","Rotor magnet","magnet",lambda:sector(16.72,17.9,16.6,14,-7),[Pos(0,0,zc)*R(18*(i+.5)) for i in range(20)])
    return L_+[q*KN for q in KP]+[q*BU for q in BA]+[q*SP_ for q in SA]+[TA*TH]
# ================================================================== the angle chip of both drives: AS5047P in TSSOP14, as the moteus n1 board carries it (footprint and lead tips +-3.121, pitch .65: hw/n1/moteus_n1.sch in github.com/mjbots/moteus); heights assumed, textbook
def tssop(): return Pos(0,0,.1)*block(5,4.4,1.,.1)
def tssop_leg(): return box(.2,.62,.15,at=(0,2.81,0)).fuse(box(.2,.38,.62,at=(0,2.36,0)))
def tssop_legs(): return [R(a)*Pos(-1.95+.65*i,0,0) for a in(0,180) for i in range(7)]
