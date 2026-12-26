"""COVERS AND SEALS. One quiet carbon face in front (lower shin cover, battery cover, knee brow), one calf shell behind, the knee shroud, the boot that carries the shape to the foot, and everything that holds and seals them.
The covers are screwed to the short lugs of the side frames; both read the places from skinfix.py. The battery cover has no screws: ten magnets hold its sides and a hook its top; the release button lifts the hook.
Air goes in behind the shin's lower edge, along the boards' ribs, through the two fans, down between guard and frame, under the guard's rear edge through the rear wall's slots to the ankle motor, and out at the heel. v2/vents.json gives every opening with its place, open area and the way the air should go; nothing else is open.
How it is drawn: every cover is cut flat, like a leather pattern (u = mm round the leg from its middle line, z = height, h = mm out of the skin), given thickness and broken edges, then wrapped onto the leg's outline. Nothing here has been built or tested; every size is assumed."""
from kit import *
import skinfix as SF
import manifold3d as m3, time as _t
K=Kit("covers"); T0=_t.time()
def say(m): print(f"  {_t.time()-T0:5.1f} s  {m}",flush=True)
CS=m3.CrossSection; W=1.8; GAP=.45; PP=L.P        # shell wall; seam to the frame: .45 in x is .8 along the skin
# ---------------------------------------------------------------- the flat pattern and the way onto the leg
ZG=np.arange(60,560.01,1.); UG=np.arange(0,85.01,.25); EN=np.array([L.env(z) for z in ZG]); YT=np.zeros((len(ZG),len(UG))); XE=L.FR+GAP/EN[:,1]; YE=(1-XE**PP)**(1/PP); UE=np.zeros(len(ZG))
_y=np.concatenate([np.linspace(0,.9,400),np.linspace(.9,1,400)[1:]])
for i,(c,a,b) in enumerate(EN):
    X=a*(1-_y**PP)**(1/PP); S=np.concatenate([[0],np.cumsum(np.hypot(np.diff(X),np.diff(b*_y)))]); YT[i]=np.interp(UG,S,_y); UE[i]=np.interp(YE[i],_y,S)
def env3(z): return tuple(np.interp(z,ZG,EN[:,k]) for k in range(3))
def ue(z): return np.interp(z,ZG,UE)                             # where a cover ends, mm round from the middle
def yn(u,z): i=np.clip((z-60),0,len(ZG)-1.001); j=np.clip(np.abs(u)/.25,0,len(UG)-1.001); i0=i.astype(int); j0=j.astype(int); f=i-i0; g=j-j0; return (YT[i0,j0]*(1-g)+YT[i0,j0+1]*g)*(1-f)+(YT[i0+1,j0]*(1-g)+YT[i0+1,j0+1]*g)*f
def skin(s):
    """wrap (u,z,h) onto the front (s=1) or back (s=-1); near the seams the depth runs square to the seam, as the frames do"""
    def f(p):
        p=np.asarray(p,float); u,z,w=p[:,0],p[:,1],-p[:,2]; c,a,b=env3(z); q=yn(u,z); x=np.clip(1-q**PP,0,1)**(1/PP); g=np.clip((np.abs(u)/ue(z)-.55)/.4,0,1); g=g*g*(3-2*g)
        xr=np.clip((a*x-(1-g)*w*x)/(a-w),0,1); return np.stack([c+s*(a-w)*xr,s*np.sign(u)*(b-w)*(1-xr**PP)**(1/PP),z],1)
    return f
def grad(p):
    F=lambda x,y,z:(np.abs((x-env3(z)[0])/env3(z)[1])**PP+np.abs(y/env3(z)[2])**PP); x,y,z=p.T; h=.1; n=np.stack([F(x+h,y,z)-F(x-h,y,z),F(x,y+h,z)-F(x,y-h,z),(F(x,y,z+2)-F(x,y,z-2))*h/2],1); return n/np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-12)
def spot(u,z,s,off=0.):
    """a place on the skin, off mm below it: +Z out, X to the pattern's u, Y up"""
    p=skin(s)(np.array([[u,z,0.]]))[0]; n=grad(p[None])[0]; return on_axis(tuple(p-n*off),n.tolist(),(0,s,0))
def knee(p):                                                      # wrap (u=y, v=angle*47, h) onto the surface of revolution about the knee axis
    c,a,b=L.env(500.); y,t,h=p[:,0],p[:,1]/47.,p[:,2]; r=c+a*(1-np.minimum(np.abs(y)/b,1)**PP)**(1/PP); d=1e-2; dr=((c+a*(1-np.minimum(np.abs(y+d)/b,1)**PP)**(1/PP))-(c+a*(1-np.minimum(np.abs(y-d)/b,1)**PP)**(1/PP)))/2/d; k=1/np.hypot(1,dr); r=r+h*k; y=y-h*k*dr; return np.stack([r*np.cos(t),y,500+r*np.sin(t)],1)
# ---------------------------------------------------------------- sheets
def poly(*pts): q=np.array(pts,float); A=np.sum(q[:,0]*np.roll(q[:,1],-1)-np.roll(q[:,0],-1)*q[:,1]); return CS([q if A>0 else q[::-1]])
def rnd(cs,r,ro=None): ro=r if ro is None else ro; return cs.offset(-r,m3.JoinType.Round,2,24).offset(r+ro,m3.JoinType.Round,2,24).offset(-ro,m3.JoinType.Round,2,24)
def rect(w,z0,z1,r=0,u=0): c=CS.square((w,z1-z0),False).translate((u-w/2,z0)); return c.offset(-r).offset(r,m3.JoinType.Round,2,32) if r else c
def between(z0,z1,i0=0.,i1=None,side=0):
    """the pattern between two heights (numbers or functions of u), i0 mm in from the seam; with i1 only the strips i0..i1"""
    zs=np.linspace(130 if callable(z0) else z0,450 if callable(z1) else z1,60) if (callable(z0) or callable(z1)) else np.linspace(z0,z1,max(3,int((z1-z0)/4)+1))
    f=lambda i:poly(*[(ue(z)-i,z) for z in zs],*[(-ue(z)+i,z) for z in zs[::-1]]); q=f(i0) if i1 is None else f(i0)-f(i1)
    U=np.linspace(-70,70,141)
    if callable(z0): q=q-poly(*[(u,z0(u)) for u in U],(70,60),(-70,60))
    if callable(z1): q=q-poly(*[(u,z1(u)) for u in U],(70,560),(-70,560))
    return q
def ringin(P,r):                                                 # every corner moved r to the inside of the outline, same number of corners
    o=[]
    for q in P:
        e=np.roll(q,-1,0)-q; e/=np.maximum(np.linalg.norm(e,axis=1,keepdims=True),1e-9); n=np.stack([-e[:,1],e[:,0]],1); k=n+np.roll(n,1,0); k/=np.maximum(np.sum(k*k,axis=1,keepdims=True)/2,.5); o.append(q+k*r)
    return o
def plate(cs,h0,h1,r0=0.,r1=0.):
    """a flat piece from h0 (inside) to h1 (outside) with its edges rounded by r0 and r1"""
    P=[q for q in cs.simplify(.01).to_polygons() if len(q)>2]; lv=[]; ks=(0,.33,.7,1.)
    if r0: lv+=[(h0+r0*(1-sin(pi/2*k)),r0*(1-cos(pi/2*k)) if k else r0) for k in ks] if False else [(h0+r0*(1-cos(pi/2*k)),r0*(1-sin(pi/2*k))) for k in ks]
    else: lv+=[(h0,0.)]
    if r1: lv+=[(h1-r1*(1-sin(pi/2*k)),r1*(1-cos(pi/2*k))) for k in ks]
    else: lv+=[(h1,0.)]
    n=sum(map(len,P)); V=[]; F=[]
    for h,r in lv: Q=np.concatenate(ringin(P,r) if r else P); V.append(np.column_stack([Q,np.full(n,h)]))
    T=np.asarray(m3.triangulate(ringin(P,r1*.5) if r1 else P)); F+=[T[:,::-1],T+n*(len(lv)-1)]; a=np.arange(n); b=np.concatenate([np.roll(np.arange(len(q)),-1)+o for q,o in zip(P,np.cumsum([0]+[len(q) for q in P[:-1]]))])
    for i in range(len(lv)-1): F+=[np.column_stack([a+i*n,b+i*n,b+(i+1)*n]),np.column_stack([a+i*n,b+(i+1)*n,a+(i+1)*n])]
    m=m3.Manifold(m3.Mesh(np.concatenate(V).astype("f4"),np.concatenate(F).astype("u4")))
    assert m.status()==m3.Error.NoError,m.status(); return m
def wrap(m,f,l=2.2): return m.refine_to_length(l).warp_batch(f)
def lathe(pts,n=48): return m3.Manifold.revolve(poly(*pts),n)
def put(m,loc): return m.transform(np.array(mat34(loc)).reshape(3,4))
def many(a): return m3.Manifold.batch_boolean(list(a),m3.OpType.Add)
def add(id,name,mat,m,group="shank",at=None,crease=32,sm=True,why=""):
    """puts a wrapped piece into the kit, with clean normals: on the skin they are those of the leg's outline itself"""
    if isinstance(m,(list,tuple)): m=many(m)
    me=m.to_mesh(); V=np.asarray(me.vert_properties)[:,:3].astype(float); F=np.asarray(me.tri_verts).astype(int); N=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); A=np.linalg.norm(N,axis=1); k=A>1e-7; F,N,A=F[k],N[k],A[k]; N/=A[:,None]
    vi=F.reshape(-1); fi=np.repeat(np.arange(len(F)),3); o=np.argsort(vi,kind="stable"); cnt=np.bincount(vi,minlength=len(V)); st=np.concatenate([[0],np.cumsum(cnt)])[:-1]; rep=cnt[vi]; i=np.repeat(np.arange(len(vi)),rep); off=np.arange(len(i))-np.repeat(np.cumsum(rep)-rep,rep); j=o[st[vi[i]]+off]
    ok=np.einsum("ij,ij->i",N[fi[i]],N[fi[j]])>cos(radians(crease)); C=np.zeros((len(vi),3)); np.add.at(C,i[ok],N[fi[j[ok]]]*A[fi[j[ok]],None]); C/=np.maximum(np.linalg.norm(C,axis=1,keepdims=True),1e-12)
    if sm and group!="thigh": g=grad(V[vi]); d=np.einsum("ij,ij->i",g,N[fi]); C=np.where((d>.988)[:,None],g,np.where((d<-.988)[:,None],-g,C))
    Q,inv=np.unique(np.round(np.column_stack([V[vi],C]),3),axis=0,return_inverse=True); T=[mat34(q) for q in (at or [Location()])]
    assert id not in K.P,id; K.P[id]=dict(id=id,name=name,mat=mat,group=group,why=why,T=T,solids=len(m.decompose()),vol_mm3=round(m.volume(),2)); K.P[id]["_"]=(Q[:,:3].astype("f4"),Q[:,3:].astype("f4"),inv.reshape(-1,3).astype("i4"))
SEAMCORD=lambda z0,s:.05 if s>0 and z0>430 else .12      # where the side seams' cords stand from the pattern's edge: they touch the frame along their whole length
def cord(s,u0,h,z0,z1,r,l=2.5):                                    # a round cord up the pattern, at u0(z), h mm out of the skin
    return CS.circle(r,14).extrude(z1-z0).refine_to_length(l).warp_batch(lambda p:skin(s)(np.column_stack([u0(z0+p[:,2])-p[:,0],z0+p[:,2],h+p[:,1]])))
def hoop(s,z,h,r,i=1.,l=2.5,f=None): U=float(ue(z))-i; f=f or skin(s); return CS.circle(r,14).extrude(2*U).refine_to_length(l).warp_batch(lambda p:f(np.column_stack([p[:,2]-U,z+p[:,0],h+p[:,1]])))
def text(t,size,r=0.):
    """printed letters as a flat pattern, centred"""
    o=CS()
    for f in Text(t,size/.75,font_path=FONT).faces():
        g=lambda w:np.array([((w@(i/60)).X,(w@(i/60)).Y) for i in range(60)]); o+=poly(*g(f.outer_wire()))-(many2([poly(*g(w)) for w in f.inner_wires()]) if f.inner_wires() else CS())
    return o.rotate(r)
def many2(l):
    o=CS()
    for q in l: o+=q
    return o
def cut(cs,l):
    for q in l: cs=cs-q
    return cs
import pickle,cable_room
import keep
CACHE=os.path.expanduser("~/v2/covers/cache"); FRAME=os.path.join(HERE,"mesh","frame.npz")
OWN=dict(collars=("guard_left",),ducts=("window_pane_left","window_pane_right","fan_collar_left","fan_collar_right"),pads=("strike_screw","window_pane_left","window_pane_right","fan_collar_left","fan_collar_right","collar_seal_left","collar_seal_right"))      # pieces of this same run that a stage cuts round
def stage(f):
    """pieces whose drawing has not changed come out of the drawer; what counts as a change: v2/keep.py, the frame's mesh, and the pieces of this run that the stage reads"""
    p=os.path.join(CACHE,f.__name__+keep.key(f,[(K.P[k]["_"][0],K.P[k]["T"]) for k in OWN.get(f.__name__,())],files=[FRAME]+([os.path.join(HERE,"duct_room.json")] if f.__name__=="ducts" else []))+".pkl"); old=set(K.P)
    if keep.ON and os.path.exists(p): K.P.update(pickle.load(open(p,"rb"))); say(f.__name__+" (kept)"); return
    try: f(); os.makedirs(CACHE,exist_ok=True); pickle.dump({k:v for k,v in K.P.items() if k not in old},open(p,"wb")); say(f"{f.__name__}  cpu {_t.process_time():.0f}")
    except Exception: import traceback; traceback.print_exc(); say("HALF DONE: "+f.__name__)
# ==== the pieces
def lug_u(z,s=1): c,a,b=L.env(z); return float(np.interp(L.width_at(SF.x_at(z,s),z)/b,YT[int(round(z-60))],UG))
def notches(zs): return [rect(26,z-5.1,z+5.1,0,q*(ue(z)-6)) for z in zs for q in(1,-1)]
SINK=lathe([(0,1),(2.4,1),(2.4,-.15),(1.4,-1.2),(1.4,-6),(0,-6)]); QSINK=lathe([(0,1),(3.6,1),(3.6,-1.1),(1.4,-1.1),(1.4,-6),(0,-6)]); LR=(1,-1)
LUG=dict(**SF.FRONT,**SF.BACK); FL,FU,BR=(140.3,283.2),(283.6,438.2),(438.6,484.); CA=(140.3,473.); REC=(440.6,477.4)
NOLIP=[rect(120,139,146.2),rect(120,279.,288.5),rect(120,433.6,439)]                      # in front only the battery cover has a turned-in edge: the boards fill the rest to 2.3 below the skin. No turned-in edge where the boot's hem, the middle member and the shelf lie behind the skin
def cover(s,cs,lugs,z,rims=(),sink=SINK,seams=True,f=None,l=2.2,nolip=()):
    """wall 1.8 with 0.45 round edges; long edges turned in to 3.6 deep with a notch over every lug; ribs inside; countersunk holes; a groove for the seal cord in the edge"""
    f=f or skin(s); lip=cut(between(z[0]+.3,z[1]-.3,0,2.)^cs,notches(lugs)+(NOLIP if s<0 else NOLIP+[rect(120,139,288.5),rect(120,433.,490)])+list(nolip)); m=many([wrap(plate(cs,-W,0,.15,.45),f,l)]+([wrap(plate(lip,-3.6,-W+.3,.3,0),f)] if lip.area()>1 else [])+[wrap(plate(r,h,-W+.1,.2,0),f) for r,h in rims])
    return m-many([put(sink(z) if callable(sink) else sink,spot(q*lug_u(z,s),z,s)) for z in lugs for q in LR]+[cord(s,lambda z_,q=q:q*(ue(z_)-.03+SEAMCORD(z[0],s)),-1.28,z[0]-1,z[1]+1,.5) for q in LR])
def ribs(zs,u0,i=1.): return [between(z-.6,z+.6,i)-rect(2*u0,z-3,z+3) for z in zs]
TOPIN=.45
DIP=6.2; INLET=(160.,169.8)                                             # the shin stands out over the piece below it: air enters here, upwards, unseen from the front
_st=lambda t:np.clip(t,0,1)**2*(3-2*np.clip(t,0,1))
_sq=lambda t:(lambda q:q*q*q*(10-15*q+6*q*q))(np.clip(t,0,1))      # as _st, but its curvature too begins and ends at nothing: no kink in a reflection
def broad(u,z): return 1-_st((np.abs(u)-(ue(z)-19.2))/12.5)       # 1 over the shin, falling over 12.5 so that no line shows, 0 from 7 before the seam, so the edges, screws and frames stay where they are
def bulge(p): u,z=p[:,0],p[:,1]; return np.column_stack([u,z,p[:,2]+4.*(.9+.1*_st((z-160)/60))*(1-_sq((z-255)/117.))*broad(u,z)])
def dip(p): u,z=p[:,0],p[:,1]; return np.column_stack([u,z,p[:,2]-np.maximum(DIP*_st((z-146)/13.)*broad(u,z),.35*_st((z-153)/6.))])      # beside the inlet it runs on 0.35 lower: the upper piece then ends there in one clean step, no two faces lie in one another
out_=lambda p:skin(1)(bulge(np.asarray(p,float))); in_=lambda p:skin(1)(dip(np.asarray(p,float)))
def shin_lower():
    m=cover(1,between(INLET[0],FL[1]),[z for z in LUG["fl"] if z>160],(INLET[0],FL[1]),f=out_,l=.75); lo=cover(1,between(FL[0],INLET[1]),[z for z in LUG["fl"] if z<176],(FL[0],INLET[1]),f=in_,l=.8)
    m=m+wrap(plate(between(281.4,284.8,2.6),-W,-1.),out_)-m3.Manifold.cube((80.,63.4,4.)).translate((-10.,-31.7,283.2)); add("shell_fl","Shin cover over the boards, with the air's hidden way in","carbon",m+lo-hoop(1,283.3,-1.35,.48,.3,f=out_),sm=False,crease=30)
def filter_():
    """foam across the inlet, on a spring strip with a tab: pulled out downwards by hand"""
    z0,z1=161.,168.; w=lambda z:float(ue(z))-11.5
    foam=m3.Manifold.cube((2*w(164),z1-z0,1.)).translate((-w(164),z0,0)).refine_to_length(1.6).warp_batch(lambda q:(lambda lo,hi:skin(1)(np.column_stack([q[:,0],q[:,1],lo+(hi-lo)*q[:,2]])))(-DIP*broad(q[:,0],q[:,1])+.55,3.6*broad(q[:,0],q[:,1])-W-.1))
    add("inlet_filter","Filter foam across the shin's air inlet","foam",foam,sm=False)
    strip=rect(2*w(164)-6,z0,z1,.8)+rect(13.,152.5,162.,3.); add("filter_strip","Spring strip that carries the filter, with its tab","steel_black",wrap(plate(strip,.12,.48,.08,.08),in_),sm=False)
def shin_upper():
    m=cover(1,between(*FU),LUG["fu"],FU,(),m3.Manifold(),f=out_)
    scoop=many([put(m3.Manifold.sphere(1.,48).scale((9.,8.,1.25)),spot(0,429.5,1)),wrap(plate(rect(10.6,425,437,1),-1.25,1),skin(1))])
    m=m-(wrap(plate(rect(80,326,336,2.),-9.,-1.15),skin(1))^m3.Manifold.cube((30.,9.6,20.)).translate((25.,16.9,321.)))      # room for the pack's vent cap
    m=m-many([wrap(plate(rect(120,282.2,285.6)+rect(120,436.7,439),-W-.3,-.95),out_),scoop]+[put(lathe([(0,-.8),(2.6,-.8),(2.6,-9),(0,-9)]),spot(q*lug_u(z),z,1)) for z in LUG["fu"] for q in LR]+[put(lathe([(0,2),(.85,2),(.85,-4),(0,-4)],20),spot(q*2.6,435.4,1)) for q in LR]); add("shell_fu","Shin cover over the battery","carbon",m)
def brow():
    m=cover(1,between(*BR)-rect(19,*REC,9.4),LUG["br"],BR); add("shell_br","Knee brow","carbon",m+wrap(plate(between(437.1,440.5,2.6)-rect(9.,436,443),-W,-1.),skin(1)))
# ---- the calf: one skin, slots only where the motors need them, the top edge sweeping up to the knee
top=lambda u:427+47*np.clip(np.abs(u)/40.,0,1)**2.6                 # 1.3 below what the socket's collar and load cell sweep when the knee bends to 120
NOTCH=[(170.,181.),(191.,217.),(227.,246.),(429.,456.5)]        # openings of the calf shell behind the frame's rear edge, under the guard: the top one lets the fan's air out to the duct, the low ones let it in again round the ankle motor
LOBE=12.9                                                         # how far the low openings reach behind the frame's rear edge: just past the rear wall's flange, so that the air drops from the duct straight into the wall's slots; the guard's rear edge covers them
def u_at(z,out): c,a,b=L.env(z); return float(np.interp(L.width_at(FT.fx(z,-1)-out,z)/b,YT[int(round(z-60))],UG))      # the pattern's u of a point `out` behind the frame's rear edge
def under_lobes(g=0.):
    q_=lambda a,b,o,R:[poly(*[(q*(u_at(z,o)-g),z) for z in np.linspace(a-g,b+g,14)],*[(q*(ue(z)+3),z) for z in np.linspace(b+g,a-g,14)]).offset(-R).offset(R,m3.JoinType.Round,2,24) for q in LR]
    return many2([c for a,b in NOTCH[:3] for c in q_(a,b,LOBE,2.)]+q_(NOTCH[3][0],478.,7.8,.1))      # above the top opening the shell ends: there the fan's collar closes against the guard
def calf():
    ca=between(CA[0],top)-under_lobes(); keep=lambda c:cut(c,[rect(120,148.8,161.2),rect(120,350.3,365.7)]); f=skin(-1); lugs=LUG["cl"]+LUG["cu"]
    m=cover(-1,ca,lugs,(CA[0],CA[1]),[(keep(r)^between(140,470,20.),-3.) for r in ribs((178,280,404,),14.)],nolip=[rect(120,156.,413.)])      # no turned-in edge and no ribs over the flange of the rear wall: there the shell lies .6 over it
    roll=(between(lambda u:top(u)-2.2,lambda u:top(u)-.35,.6)); m=m+wrap(plate(cut(roll,notches([])+[rect(27,415,434)]),-4.2,-W+.2,.6,0),f)      # the top edge is rolled inwards (not in the middle: the knee drive's gland swings to within 1 mm there), so that it reads as thick and the trouser does not catch
    fo=cut(between(CA[0]+7.,lambda u:top(u)-4.5,3.6)-under_lobes(1.5),[n.offset(.6) for n in notches(lugs)]+[keep(r).offset(.5) for r in ribs((178,280,404,),14.)]).offset(-.8).offset(.8,m3.JoinType.Round,2,32)      # bright film against the cans' heat; its metal is a vapour coat, too thin to short anything
    fo=[q for q in fo.decompose() if q.area()>60.]; print("calf film",round(sum(q.area() for q in fo)/100),"cm2 of",round(ca.area()/100),"cm2 of shell")
    add("calf_film","Bright metallised film inside the calf shell","al_milled",[wrap(plate(q,-W-.05,-W-.01),f,1.6) for q in fo])
    add("shell_ca","Calf shell","carbon",m)
    dams=many2([rect(2*float(u_at(z,13.6)),z-1.5,z+1.5) for z in(165.,259.,407.)]); add("wall_foam","Three foam strips between rear wall and calf shell: the air goes into the slots and nowhere else","foam",wrap(plate(dams,-3.95,-W-.06),f,1.6)-solids("frame",[(-90.,0.),(0.,60.),(150.,420.)],("rear_wall",))[0],sm=False)
# ---- knee shroud: leaves of revolution about the knee axis, one inside the other
V=lambda a:radians(a)*47
CAPS=[(q*u,54.) for u in(12.,30.) for q in LR]
def leaf(a0,a1,w,h0,h1,r=6.,holes=()): return wrap(plate(cut(rect(2*w,V(a0),V(a1),r),holes),h0,h1,.2,.4),knee,2.)
def kplace(u,a,h=0.):
    p=knee(np.array([[u,V(a),h],[u,V(a),h+1.],[u+.1,V(a),h]])); return on_axis(tuple(p[0]),(p[1]-p[0]).tolist(),(0,1,0))
LEAF=[(-2.3,-8,48.4),(-3.8,-16,42),(-5.3,-24,34)]
STUD=(13.,-4.,-12.)                                                   # where each stud stands on the piece above, knee straight: at the lower end of its slot. Bending turns the cap up and back; the stud first runs free up the slot, then takes the leaf along; straightening pushes it home
FREE=[a1-5-s-1.6 for (h,a0,a1),s in zip(LEAF,STUD)]                    # degrees a stud runs before it takes its leaf along
def shroud():
    pad=rect(34,V(17),V(17)+22,10.9); lines=many2([rect(5,V(a)-.75,V(a)+.75,.7,u+(3.6 if i%2 else 0)) for i,a in enumerate(np.arange(18.5,45,3.1)) for u in np.arange(-25,25,7.2)])^pad.offset(-1.6)
    room=many2([poly((q*41,V(16)),(q*35.3,V(44)),(q*35.3,V(70)),(q*60,V(70)),(q*60,V(37))) for q in LR])          # the upper corners stay clear of the frames' rear edges at 120 degrees
    sh=(rect(80,V(9),V(60),6.)-room).offset(-2.5,m3.JoinType.Round,2,32).offset(2.5,m3.JoinType.Round,2,32); c=wrap(plate(sh,-2.,-.2,.2,.4),knee,2.)-wrap(plate(pad,-1.1,1.),knee)-many([put(SINK,kplace(u,a,-.2)) for u,a in CAPS]); add("knee_cap","Knee cap, turns with the thigh","carbon",c,group="thigh")
    add("knee_pad","Kneeling pad with short grip slots","rubber",wrap(plate(pad.offset(-.1),-1.1,.15,0,.6)-plate(lines,-.45,1),knee,1.8),group="thigh",sm=False)
    K.add("cap_screw_m25","Countersunk screw M2.5 x 8, knee cap","steel_black",screw(2.5,8,"flat"),at=[kplace(u,a,-.3) for u,a in CAPS],group="thigh")
    for i,(h,a0,a1) in enumerate(LEAF):
        sl=[rect(2.4,V(STUD[i])-1.4,V(a1-5),1.15,q*(34.5-2.6*i)) for q in LR]; add(f"knee_leaf_{i+1}",f"Knee shroud leaf {i+1}, slides under the cap","al_black",leaf(a0,a1,39.6,h-1.2,h,6.,sl),sm=False)
        add(f"wiper_{i+1}",f"Wiper lip of shroud leaf {i+1}","rubber",wrap(plate(rect(2*39.6-13,V(a0)-(1.6 if i<2 else .8),V(a0)-.02,.6 if i<2 else .35),h-1.2,h+.12,.2,.3),knee,2.),sm=False)
    add("wiper_cap","Wiper lip of the knee cap","rubber",wrap(plate(rect(67,V(9)-1.8,V(9)-.02,.6),-2.2,-.3,.2,.4),knee,2.),group="thigh",sm=False)
    for i in range(3): h=LEAF[i][0]; K.add(f"slide_stud_{i+1}",f"Slide stud in the slot of leaf {i+1}","brass",turned([(0,.28),(1.05,.28),(1.05,-1.22),(1.9,-1.22),(1.9,-1.42),(0,-1.45)]),at=[kplace(q*(34.5-2.6*i),STUD[i],h) for q in LR],group="thigh" if i==0 else "shank")
def follow():
    """how far each leaf has turned with the thigh when the knee is bent by d degrees: max(0, d - from)"""
    t=0; o={}
    for i,f in enumerate(FREE): t+=f; o[f"covers/knee_leaf_{i+1}"]=o[f"covers/wiper_{i+1}"]=round(t,1); 
    for i in(1,2): o[f"covers/slide_stud_{i+1}"]=o[f"covers/knee_leaf_{i}"]
    json.dump(dict(what="knee shroud: a leaf stands still until the knee is bent by its number of degrees, from there it turns with the thigh about the knee axis: angle = max(0, bend - number). slide_stud_1 sits in the cap and turns with the thigh",turns_from_deg=o,taken_by={**{f"covers/knee_leaf_{i}":f"covers/slide_stud_{i}" for i in(1,2,3)},**{f"covers/wiper_{i}":f"covers/knee_leaf_{i}" for i in(1,2,3)},**{f"covers/slide_stud_{i+1}":f"covers/knee_leaf_{i}" for i in(1,2)}}),open(os.path.join(HERE,"leaves.json"),"w"),indent=1)
# ---- the boot: two soft halves between the shells and the foot's cowl; the ears of the frames stand between them. The lower edge clips into a groove of the cowl's rim and turns with the foot
RIM=[(-64,92.6),(-50,92.8),(-44,91.8),(-40,89.8),(-36,86.2),(-32,82.7),(-28,79.8),(-24,77.5),(-20,75.5),(-16,74),(-12,72.8),(-8,72.2),(0,72.1),(4,72.6),(8,73.7),(12,75.9),(16,78.9),(20,81.5),(26,83.2),(34,83.6),(70,83.6)]      # the cowl's rim (x, z), from the foot's owner
BOOT=dict(top=139.,hem=145.5,z0=78.,folds=(98.,132.),n=4,deep=2.6,t=1.3)
def boot():
    B=BOOT; zs=np.concatenate([np.arange(B["z0"],B["folds"][0],1.),np.arange(B["folds"][0],B["folds"][1],.5),np.arange(B["folds"][1],B["top"],1.),[B["top"],B["top"]+.6,B["top"]+1.2],np.arange(B["top"]+2,B["hem"]+.01,1.)]); n=288; T=2*pi*np.arange(n)/n
    def ringat(z,off,plain=False):
        c,a,b=L.env(z); f=B["folds"]; d=B["deep"]*(.5-.5*cos(2*pi*B["n"]*(z-f[0])/(f[1]-f[0]))) if f[0]<z<f[1] and not plain else 0.
        if z>B["top"]: d=2.1*min(1,(z-B["top"])/1.2)                                   # the hem goes under the shells' lower edge
        ca,sa=np.cos(T),np.sin(T); d=d*(1-.64*np.clip(2*ca,0,1)) if z<B["folds"][1] else d      # shallower folds in front: the helper spring's discs stand 0.9 behind them
        if 96<z<108: yy=(b-1)*np.abs(sa)**(2/PP); k=np.clip((10.-yy)/4.,0,1); k=(ca<0)*k*k*(3-2*k); d=d*(1-k)-.9*k*np.sin(np.pi*(z-96)/12.)      # behind the ankle the lowest fold is flat and stands out by 0.9: the spring's rod end swings close by
        a=a-d-off; b=b-d-off; return np.c_[c+a*np.sign(ca)*np.abs(ca)**(2/PP),b*np.sign(sa)*np.abs(sa)**(2/PP),np.full(n,z)]
    def tubeof(zs,o0,o1,plain=False):
        m_=len(zs); V=np.concatenate([ringat(z,o0,plain) for z in zs]+[ringat(z,o1,plain) for z in zs]); F=[]; a=np.arange(n); b=(a+1)%n
        for i in range(m_-1): o=i*n; F+=[np.c_[o+a,o+b,o+n+b],np.c_[o+a,o+n+b,o+n+a]]; o+=m_*n; F+=[np.c_[o+a,o+n+b,o+b],np.c_[o+a,o+n+a,o+n+b]]
        e=(m_-1)*n; F+=[np.c_[a,m_*n+b,b],np.c_[a,m_*n+a,m_*n+b],np.c_[e+a,e+b,e+m_*n+b],np.c_[e+a,e+m_*n+b,e+m_*n+a]]
        m=m3.Manifold(m3.Mesh(V.astype("f4"),np.concatenate(F).astype("u4"))); assert m.status()==m3.Error.NoError,m.status(); return m
    alongy=lambda cs:cs.extrude(200).translate((0,0,-100)).transform(np.array([[1,0,0,0],[0,0,-1,0],[0,1,0,0]],float))
    ear=put(lathe([(0,-99),(19.3,-99),(19.3,99),(0,99)],96),Pos(0,0,92)*Rot(90,0,0)); z=np.linspace(100,150,40); xf=[L.env(q)[0]+L.FR*L.env(q)[1]+GAP for q in z]; xb=[L.env(q)[0]-L.FR*L.env(q)[1]-GAP for q in z]; w=[(xf[i],z[i]) for i in range(40)]+[(xb[i],z[i]) for i in range(39,-1,-1) if z[i]>118]
    low=[(-38.05,117.),(-34.5,102.5),(-27.7,90.4),(-27.7,60),(17.6,60),(17.6,91.)]; ears=alongy(m3.CrossSection([np.array(w+low)]).offset(.25,m3.JoinType.Round,2,24))+ear
    from scipy.interpolate import PchipInterpolator; rim_=PchipInterpolator(*zip(*RIM)); xs_=np.linspace(-64,70,200); below=lambda dz:alongy(poly(*[(float(x),float(rim_(x))+dz) for x in xs_],(70,40),(-64,40))); R=.15                                   # sits .15 above the rim
    m=tubeof(zs,0.,B["t"])-ears-below(R); lipz=np.arange(74.,98.,1.); away=m3.Manifold.cube((58.2,200,60)).translate((-40.5,-100,60))                      # the bead only where the cowl has its groove: x under -40.5 and over 17.7
    ear2=CS([np.array(w+low)]).offset(.25,m3.JoinType.Round,2,24)+CS.circle(19.3,64).translate((0,92)); z2=poly((-80,60),(-18,60),(-18,150),(-80,150))-poly(*[(float(x),float(rim_(x))-4.7) for x in xs_],(70,40),(-64,40),(-80,40),(-80,87.9))-ear2; z2=max(z2.decompose(),key=lambda q:q.area())
    zone=z2.offset(-5.).offset(5.,m3.JoinType.Round,2,40)+(z2^poly((-80,97),(-18,97),(-18,150),(-80,150)))+poly((17.7,40),(80,40),(80,160),(17.7,160))+poly((-18,100),(18,100),(18,160),(-18,160)); m=m^alongy(zone)      # one outline for body and lip behind the ankle, its free corner in a radius of 5
    skirt=(tubeof(lipz,-.7,-.03,True)^(below(R+.6)-below(-4.7)))^alongy(zone); bead=(tubeof(lipz,-.1,1.42,True)^(below(-1.25)-below(-3.45)))-away; hold=(tubeof(lipz,-.7,.6,True)^(below(R+1.2)-below(R)))^alongy(zone)
    rest=tubeof([140.2,140.7,141.3],1.1,2.7)-ears; m=m+(rest^alongy(zone))      # a soft ledge under the spring hoop, so that it cannot slip down
    lip=(skirt+bead+hold)-ears      # a lip 0.7 proud of the cowl that hides the groove, with a bead 2.2 high that clips into it
    m=m+lip; h=sorted(m.decompose(),key=lambda q:-q.volume())[:2]; h.sort(key=lambda q:q.bounding_box()[0])
    for q,nm,t in zip(h,("back","front"),("behind the ankle","in front of the ankle")): add("boot_"+nm,"Ankle boot, soft, four folds, "+t,"rubber",q,sm=False,crease=40)
    for s_,nm,t in((1,"front","the shin cover"),(-1,"back","the calf shell")): add("boot_hoop_"+nm,"Spring hoop that presses the boot's hem against "+t,"steel",wrap(plate(between(141.5,144.7,3.),-4.6,-3.45,.2,.2),skin(s_)))
def seals():
    for k,s,z in(("fl",1,FL),("fu",1,FU),("br",1,(BR[0],482.)),("ca",-1,(CA[0],470.))):
        for q in LR: add(f"cord_{k}_{'left' if q*s>0 else 'right'}","Seal cord in the seam, "+dict(fl="shin cover, lower",fu="shin cover, upper",br="knee brow",ca="calf")[k]+(", left" if q*s>0 else ", right"),"silicone_dark",many([cord(s,lambda z_:q*(ue(z_)+SEAMCORD(z[0],s)),-1.28,a,b,.47) for a,b in ([(z[0]+.4,z[1]-.4)] if k!="ca" else [(z[0]+.4,169.),(182.,190.),(218.,226.),(247.,428.)])]),sm=False)
    add("cord_cross_low","Seal cord in the cross seam below the battery","silicone_dark",hoop(1,283.3,-1.35,.47,.4,f=out_),sm=False)
def fixings():
    FX=[(z,1,q) for k in("fl","br") for z in LUG[k] for q in LR]+[(z,-1,q) for k in("cl","cu") for z in LUG[k] for q in LR]
    K.add("cover_screw","Countersunk screw M2.5 x 4","steel_black",screw(2.5,4,"flat"),at=[spot(q*lug_u(z,s),z,s,.15) for z,s,q in FX])
    MG=[(q*lug_u(z),z) for z in LUG["fu"] for q in LR]; K.add("cover_magnet","Magnet 5 x 1 in the battery cover","magnet",chamf(cyl(2.5,1.,-.5),.12),at=[spot(u,z,1,1.32) for u,z in MG]); K.add("strike_screw","Steel strike screw M2.5 x 2.2, holds the magnet","steel",screw(2.5,2.2,"set"),at=[spot(u,z,1,1.95) for u,z in MG])
# ---- the dark recess: battery release, charge port, touch key and lights in one upright line
def recess():
    f=skin(1); R=rect(19,*REC,9.4); ov=lambda z,w=12.6,h=3.8:rect(w,z-h/2,z+h/2,h/2-.05); BB,CH=445.2,455.; c=lambda off=0.:spot(0,CH,1,off)
    hs=[ov(BB).offset(.25),CS.circle(7.5,64).translate((0,CH)),rect(5.,464.7,466.8,.2,3.8),rect(8.8,436,443.25)]
    barrel=put(lathe([(7.4,-.5),(8.1,-.5),(8.1,-9.),(7.4,-9.)],72),c()); foot=spot(0,CH,1)       # the collar reaches down to the seal on the boards' charge barrel
    p=wrap(plate(cut(R.offset(-.1),hs),-2.5,-1.,.1,.25),f,1.6)+(barrel-wrap(plate(ov(BB).offset(.3),-9.,0),f,1.6)-wrap(plate(ov(BB).offset(1.6)-rect(7.6,430,460),-12.,-2.5),f,1.6))-put(lathe([(0,0),(7.4,0),(7.4,-12),(0,-12)],72),c())-wrap(plate(rect(13.4,464.3,475.6,3.),-1.3,0),f,1.6)
    add("panel_gasket","Gasket round the control panel","silicone_dark",wrap(plate(R.offset(1.4)-R.offset(.0)-rect(9.2,436,443.3),-2.45,-W-.02),f,1.6)); K.add("charge_gasket","Foam ring between the collar and the charge barrel","foam",tube(8.1,6.6,1.),at=c(10.))
    # two ears 0.9 wide at the button's ends, behind the panel's hole (which is 0.25 wider than the button), keep it from leaving forwards; none in the middle, where the charge sleeve stands
    add("release_button","Battery release button","al_bead",wrap(plate(ov(BB),-3.4,-.7,.2,.5)+plate(ov(BB).offset(.9)-rect(8.4,430,460),-3.4,-2.75,.1,.1)-plate(poly((-2.0,BB-.9),(2.0,BB-.9),(0,BB+1.2)),-1.,0),f,1.4))
    film=rect(13.2,464.4,475.5,2.9); t_=rect(18.,463.3,467.6,1.).translate((6.8,0)); c_,a_,b_=L.env(464.); xs=c_+(a_-2.65)*(1-(15.6/(b_-2.65))**PP)**(1/PP)
    way=[(xs,463.4),(xs-.45,449.5),(xs-.9,448.5),(xs-1.4,449.2),(xs-1.6,460.),(xs-2.3,461.),(xs-3.,460.),(xs-4.,450.),(xs-5.,448.6),(xs-6.5,449.),(25.4,467.5),(24.4,469.6),(23.4,469.6),(22.8,468.),(22.8,463.4)]      # the film's tail: folded behind the panel, about 60 of free length, then from above into the socket of the knee node at (22.8, 13.6, 465.4)
    import shapely.geometry as sg; b=sg.LineString(way).buffer(.1,cap_style=2,join_style=1); rib=poly(*list(b.exterior.coords)[:-1]).extrude(4.4).transform(np.array([[1,0,0,0],[0,0,-1,15.8],[0,1,0,0]],float))
    add("touch_film","Touch key and three lights on one printed film, with its folded tail","kapton",[wrap(plate(film,-1.28,-1.02,0,.05),f,1.6),wrap(plate(rect(4.4,464.8,466.6,.1,3.8),-2.75,-1.03),f,1.4),wrap(plate(t_,-2.75,-2.55),f,1.4),rib])
    add("touch_marks","Marks on the touch key: ring and three light windows","led",[wrap(plate((CS.circle(2.3,40)-CS.circle(1.85,40)-rect(1.4,.3,4)+rect(.5,.6,2.8)).translate((0,469.6)),-1.05,-.98),f,1.6)]+[wrap(plate(CS.circle(.6,24).translate((u,473.8)),-1.05,-.98),f,1.6) for u in(-3.4,0,3.4)],sm=False)
    HY=5.9; pins=many([put(lathe([(0,-9),(.3,-9),(.3,9),(0,9)],20),c(1.9)*Rot(0,0,a)*Pos(0,HY,-1.25)*Rot(0,90,0)) for a in(0,180)])          # the hinge pins run through the wall of the collar on both sides
    half=lambda:(chamf(cyl(7.2,.8,-.8),.15)&Pos(0,3.7,-1)*Box(20,7.2,6))-Pos(0,HY+.5,0)*Box(4.8,3.1,4)+Pos(0,HY,-1.25)*Rot(0,90,0)*Pos(0,0,-2.2)*(cyl(.65,2.)-cyl(.37,8,-1))+Pos(-1.2,HY-.85,-.8)*Box(2.,.9,.5)-Pos(2.,HY,-.45)*Rot(0,90,0)*cyl(.13,1.4)
    K.add("charge_door","Half door of the charge port, opens inwards","plastic_black",half(),at=[c(1.9)*Rot(0,0,a) for a in(0,180)]); K.add("door_pin","Hinge pin of a half door, through the collar","steel_ground",cyl(.3,10.8,-5.4),at=[c(1.9)*Rot(0,0,a)*Pos(0,HY,-1.25)*Rot(0,90,0) for a in(0,180)]); K.add("door_spring","Spring of a half door, on its pin","steel",coil(.8,.2,1.4,4)+Pos(.8,0,1.2)*cyl(.1,1.35)+Pos(0,.75,.1)*Rot(-90,0,0)*cyl(.1,.68),at=[c(1.9)*Rot(0,0,a)*Pos(.65,HY,-1.25)*Rot(0,90,0) for a in(0,180)])
    p=p-pins; add("panel","Control panel, dark, set 1 below the skin, with the collar of the charge port","plastic_black",p)
    # behind the panel: rocker that lets the cover go, its springs and its bracket
    PV=447.7; bore=lambda r:put(lathe([(0,-20),(r,-20),(r,20),(0,20)],32),spot(0,PV,1,4.15)*Rot(0,90,0)); wall=[rect(1.4,440.8,449.6,.5,q*8.1) for q in LR]; add("rocker_bracket","Bracket of the release rocker, bonded to the panel","al_black",[wrap(plate(e,-7.9,-2.52,.2,0),f,1.4)-bore(.6) for e in wall]+[wrap(plate(rect(17.6,440.8,446.,.6),-7.9,-7.1,.2,.2),f,1.4)])
    r=rect(13.6,440.2,448.95,1.)-rect(11.4,446.4,460); add("release_rocker","Release rocker with its hook","steel",[wrap(plate(r,-4.8,-3.42,.2,.2),f,1.4)-bore(.65),wrap(plate(rect(4.4,440.35,441.75,.3),-3.6,-1.8,0,.3),f,1.)])
    K.add("rocker_pin","Pin of the rocker","steel_ground",pin(1.2,3.),at=[spot(0,PV,1,4.15)*Pos(x,0,0)*Rot(0,90,0) for x in(-8.6,5.6)]); K.add("rocker_spring","Spring of the rocker","steel",coil(1.3,.35,2.3,3),at=[spot(x,444.4,1,7.1) for x in(-4.4,4.4)])
    add("keeper","Keeper of the battery cover, spring steel","steel",wrap(plate(rect(8,434.4,442.9,.8)-rect(5.2,440.,442.4,.4)-many2([CS.circle(.85,20).translate((q*2.6,435.4)) for q in LR]),-2.5,-1.85),f,1.4)); K.add("keeper_rivet","Plastic rivet of the keeper, melted over","plastic_black",turned([(0,0),(1.4,0),(1.3,-.35),(.8,-.4),(.8,-1.95),(1.25,-2.),(1.15,-2.3),(0,-2.35)]),at=[spot(q*2.6,435.4,1,.1) for q in LR])
# ==== air: a wall between the two drives, a fan and its collar in each side, a guard outside each frame that makes a duct of its cooled face
import flat as FT
import shapely.geometry as sg
def side_tools():
    G=np.vectorize(SF.gap); return lambda x,z,d:np.where(d<=0,d-G(z),-G(z)*(1-np.clip(d,0,9)/4.))              # flat depth -2..0 is the guard's own wall, 0..4 the way down to the skin, whatever the gap is there
def both(id,name,mat,m,**k):
    for n,q in(("left",m),("right",FT.flip(m) if not isinstance(m,tuple) else m[1])): add(f"{id}_{n}",f"{name}, {n}",mat,q[0] if isinstance(q,tuple) else q,sm=False,crease=35,**k)
JOINT_SCREWS=dict(knee=[(-22.,475.2),(18.2,472.1)],ankle=[(-12.,115.),(9.,116.2)])      # in the guard's edge, 2 to 3 outside the circle
def guard_plan():
    """the guard's outline: the frame's, with an even rear edge behind it, open round the two joints"""
    PF=FT.profile(); zz=np.linspace(135.5,493,150); band=sg.Polygon([(FT.fx(z,-1)+1.2-SF.back(z)*10.2/9,z) for z in zz]+[(-8,z) for z in zz[::-1]]).buffer(0)
    whole=PF.buffer(-1.2).union(band); D=[sg.Point(0,500).buffer(SF.KNEE_R,96),sg.Point(0,92).buffer(SF.ANKLE_R,96)]; big=lambda p:max(FT.polys(p),key=lambda q:q.area)
    return big(FT.rnd(whole.difference(FT.uni(D)),1.2,1.)),[big(FT.rnd(whole.intersection(d.buffer(-.6)),1.2,1.)) for d in D],whole
PAINT="paint_titan" if "paint_titan" in MATS else "al_titan"
PANE=(-12.,334.); LEVER_=(2.,449.5,26.,33.); LEVEROPEN=(1.5,449.5,25.,33.)
CABLE=[(-6.2,49.62,479.5),(-9.07,49.76,480.37),(-11.94,50.06,481.24),(-15.29,50.25,482.25),(-18.64,50.11,483.26),(-22.47,49.59,484.42),(-25.26,49.4,485.26),(-28.13,48.6,486.13),(-30.23,46.4,486.77),(-31.,43.4,487.)]      # middle of the thigh cable from its coil to the frame's hole: the loom owner's line
def y_(p,a,b): return FT.add([m3.CrossSection([np.array(sg.polygon.orient(q,1.).exterior.coords)[:-1]]).extrude(b-a).transform(np.array([[1,0,0,0],[0,0,1,a],[0,1,0,0]],float)) for q in FT.polys(p)])
def coil_room(cp,W_):
    """under the left knee cap: a channel for the thigh cable from its coil to the hole in the frame, a pinch at its mouth, a stop over the plug's collar, and six ribs that keep the coil flat. Returns the solid and its plan"""
    P=[np.array(q) for q in CABLE]; seg=lambda a,b,w,cs=1:sg.LineString([(a[0],a[2]),(b[0],b[2])]).buffer(w,cap_style=cs); B=[]; cut=[]; plan=[]
    m_=P[0]+(P[1]-P[0])*4./np.linalg.norm(P[1]-P[0]); B.append(y_(seg(P[0],m_,1.2,2),47.95,60.)); cut.append(y_(seg(P[0]-(P[1]-P[0]),m_+(m_-P[0])*.05,.4,2),40.,51.4)); plan.append(seg(P[0],m_,1.2,2))
    Q=[m_]+P[2:]
    for a,b in zip(Q[:-1],Q[1:]):
        B.append(y_(seg(a,b,2.2),max(min(a[1],b[1])-.9,46.),60.)); plan.append(seg(a,b,2.2)); t=[m3.Manifold.sphere(1.2,24).translate((q[0],y,q[2])) for q in(a,b) for y in(q[1],q[1]-9.)]; cut.append(m3.Manifold.batch_hull(t))
    B.append(y_(sg.Point(-31.,487.).buffer(2.9),46.,60.)); plan.append(sg.Point(-31.,487.).buffer(2.9))
    for k in range(6): a=radians(30+60*k); q=seg((14*cos(a),0,500+14*sin(a)),(22*cos(a),0,500+22*sin(a)),.5,2); B.append(y_(q,51.75,60.)); plan.append(q)
    room=FT.bend(FT.prism(cp.buffer(-.3),[(-1.,0),(16.,0)]),W_,2.); fr=solids("frame",[(-60.,10.),(20.,60.),(470.,500.)],("frame_left",))[0]
    m=(FT.add(B)^room)-many(cut)-fr
    for d in((0,.4,0),(.4,0,0),(-.4,0,0),(0,0,.4),(0,0,-.4),(.3,.3,.3),(-.3,.3,-.3)): m=m-fr.translate(d)
    return m,FT.uni(plan),many(cut[1:])
FOAM=.9
def over_skin(P,a,b,l=1.5):
    """a layer over the plan P from height a to height b; heights are functions of (x, z) that give |y|"""
    return FT.prism(P,[(0,0),(1,0)]).refine_to_length(l).warp_batch(lambda q:(lambda lo,hi:np.c_[q[:,0],hi-(hi-lo)*q[:,2],q[:,1]])(a(q[:,0],q[:,1]),b(q[:,0],q[:,1])))
def passed(x,z): return np.max([FT.Wv(x,z-t,0.) for t in np.linspace(0,SF.GUARD_LIFT,9)],0)      # the farthest out the skin stands on the 8 the guard is slid up
def guards():
    W_=side_tools(); GP,CP,whole=guard_plan(); out_at=lambda x,z,s_: FTplace(x,z,s_)*Pos(0,0,SF.gap(z)+2.-.12)
    rp=FT.rect(*PANE,41,183,10.5); reb=FT.rect(*PANE,45.5,187.5,12.75); lev=FT.rect(*LEVEROPEN,8); tx,tz=SF.GUARD_TURN
    gt=SF.gap(tz); hd=FTplace(tx,tz,1)*Pos(0,0,gt+1.); hx,hz=hd.position.X,hd.position.Z                       # the quarter turn stands square to the skin, so its head comes out beside its foot
    low=FT.prism(sg.box(-72,360,-45,466),[(0,0),(9,0)]).refine_to_length(1.5).warp_batch(lambda q:np.c_[q[:,0],np.max([FT.Wv(q[:,0],q[:,1]-t,0.) for t in np.linspace(0,8,9)],0)+.25-q[:,2],q[:,1]])      # room for the calf shell while the guard is still 8 low on its studs
    for left in(True,False):
        P=GP.difference(rp).difference(sg.Point(hx,hz).buffer(4.9,32)); P=P.difference(lev) if left else P
        m=FT.prism(P,[(-2,.9),(-1.75,.45),(-1.2,.12),(-.7,0),(0,0)])-FT.prism(reb,[(-3,0),(-.95,0)])
        heads=[]; rim=GP.intersection(whole.difference(whole.buffer(-1.6))); arc=sg.Point(0,500).buffer(SF.KNEE_R+8.2,96).difference(sg.Point(0,500).buffer(SF.KNEE_R+6.4,96)).intersection(GP.buffer(-.05)); rim=rim.union(arc.difference(sg.box(-12.3,420,16.3,480)) if left else arc)      # the arc under the knee cap: the fan's air stays in the duct and does not get into the hollow cap (on the left the lever's rim is a part of it)
        rm=[FT.prism(rim,[(-.2,0),(3.86,0)])]
        for a,b in SF.GUARD_STUDS:                                                    # keyhole block: the stud's head goes in 8 above, the lips slide under it
            blk=FT.rect(a,b+4,13,25,3).intersection(GP.buffer(-.3)); hole=lambda q:sg.Point(a,b).buffer(q).union(sg.box(a-q,b,a+q,b+8)).union(sg.Point(a,b+8).buffer(4.4)); rm.append(FT.prism(blk,[(-.2,0),(3.6,.4)])-FT.prism(hole(2.5),[(.3,0),(5,0)])-FT.prism(hole(4.4),[(.3,0),(1.9,0)]))
        rm.append(FT.prism(sg.Point(hx,hz).buffer(6.6).intersection(whole.buffer(-.1)),[(-.6,0),(3.,.3)]))
        if left: rm.append(FT.prism(FT.rect(*LEVER_[:2],29.,47.,6.5).difference(lev).intersection(GP.buffer(-.25)),[(-.2,0),(3.86,0)]))
        for (cx,cz),R,cp,nm in(((0,500),SF.KNEE_R,CP[0],"knee"),((0,92),SF.ANKLE_R,CP[1],"ankle")):          # the caps: tabs under the guard's edge, two small screws each
            tab=sg.Point(cx,cz).buffer(R+6.,64).difference(sg.Point(cx,cz).buffer(R-3.,64)).intersection(whole.buffer(-2.)); tab=tab.difference(sg.box(-14.5,425,18.5,480)) if left and nm=="knee" else tab
            P0=JOINT_SCREWS[nm]; c=FT.prism(cp,[(-2,.8),(-1.2,0),(0,0)])+FT.prism(tab,[(.12,0),(1.9,.2)])+FT.prism(tab.intersection(cp.buffer(-.2)),[(-.3,0),(.5,0)])+FT.prism(cp.intersection(whole.difference(whole.buffer(-1.6))),[(-.2,0),(3.86,0)])
            ri=R*.36; c-=FT.prism(sg.Point(cx,cz).buffer(ri+.6,64).difference(sg.Point(cx,cz).buffer(ri,64)),[(-3,0),(-1.55,0)])+FT.prism(sg.Point(cx,cz).buffer(ri,64),[(-3,0)]+[(-2+.8*(1-q*q),ri*(1-q)) for q in(1.,.9,.78,.62,.42,.22)],1.2)      # one turned ring and a dish 0.8 deep inside it
            c=FT.bend(c,W_,2.)-many([put(m3.Manifold.cylinder(6.,.8,.8,24).translate((0,0,-5.)),out_at(a,b,1)) for a,b in P0]); heads+=[(a,b) for a,b in P0]; coil=sg.Polygon()
            if nm=="ankle": c=c-over_skin(cp.buffer(3.),lambda x,z:np.full(len(x),12.),lambda x,z:passed(x,z)+.15)-m3.Manifold.cube((18.4,12.,7.2)).translate((-4.8,19.95,74.5))      # there the foot's front cowl passes
            if nm=="knee": c=c-over_skin(tab.buffer(1.).difference(cp.buffer(.3)),lambda x,z:np.min([FT.Wv(x,z+t,0.)+np.vectorize(SF.gap)(z+t) for t in np.linspace(0,SF.GUARD_LIFT,9)],0)-.12,lambda x,z:np.full(len(x),75.))      # this cap is on the leg before the guard: the guard slides up over its tabs
            if left and nm=="knee": extra,coil,way=coil_room(cp,W_); c=(c-way)+extra; q=sorted(c.decompose(),key=lambda t:-t.volume()); print("knee cap bodies",[round(t.volume(),1) for t in q][:5]); c=q[0]
            add(f"{nm}_guard_cap_{'left' if left else 'right'}",f"Touch guard over the {nm} joint, hollow, not the bearing's own cap, {'left' if left else 'right'}","plastic_black",c if left else FT.flip(c),sm=False,crease=35)
            fl=FT.bend(FT.prism(cp.buffer(-2.6).difference(tab.buffer(.6)).difference(coil.buffer(.5)),[(.01,0),(.05,0)]),W_); add(f"{nm}_cap_film_{'left' if left else 'right'}",f"Bright film inside the {nm} touch guard, {'left' if left else 'right'}","al_milled",fl if left else FT.flip(fl),sm=False)
        lever_rim=FT.rect(*LEVER_[:2],29.,47.,6.5).difference(lev).intersection(GP.buffer(-.25)); foot_=rim.union(lever_rim) if left else rim; blocks=FT.uni([FT.rect(a,b+4,13.4,25.4,3) for a,b in SF.GUARD_STUDS])
        m=m+FT.add(rm)
        m=FT.bend(m,W_)-low-over_skin(whole.buffer(3.),lambda x,z:np.full(len(x),12.),lambda x,z:passed(x,z)+FOAM)+FT.bend(FT.prism(FT.rnd(sg.box(-2.5,171.5,7.5,178.5),1.5,0),[(-.3,0),(3.6,0),(3.95,.35)]),W_)-many([put(lathe([(0,2),(2.25,2),(2.25,-.2),(1.15,-1.3),(1.15,-2.6),(0,-2.6)]),out_at(a,b,1)) for a,b in heads]+[m3.Manifold.batch_hull([put(m3.Manifold.cylinder(h_,r_,r_,40).translate((0,0,z_)),FTplace(a,b,1)).translate((0,0,q)) for q in(0,8)]) for a,b in SF.GUARD_STUDS for z_,h_,r_ in((SF.gap(130.)-1.95,1.6,4.3),(0.,4.3,2.45))])      # the keyholes swept along the 8 the guard slides; countersinks on the screws' own axes, square to the skin
        m=m-many([put(lathe([(0,gt+3.5),(5.15,gt+3.5),(5.15,gt+.5),(2.7,gt+.5),(2.7,-1.),(0,-1.)]),FTplace(tx,tz,1)),put(m3.Manifold.cube((9.8,2.1,gt+4.)).translate((-4.9,-1.05,-1.)),FTplace(tx,tz,1))]); base_=m3.Manifold.cube((6.4,14.,17.)).translate((3.,36.4,457.4)); m=m-base_ if left else m      # there the lever's housing passes while the guard is slid up
        fo=over_skin(foot_.buffer(-.12).difference(blocks),lambda x,z:FT.Wv(x,z,0.)+.02,lambda x,z:passed(x,z)+FOAM-.02)-many([put(m3.Manifold.cylinder(9.,3.2,3.2,24).translate((0,0,-3.)),out_at(a,b,1)) for a,b in heads]); fo=(fo-base_ if left else fo)-m
        n="left" if left else "right"; m=m if left else FT.flip(m); fo=fo if left else FT.flip(fo); add(f"guard_foam_{n}",f"Foam strip under the guard's rim, closes the duct against frame and calf shell, {n}","foam",[q for q in fo.decompose() if q.volume()>1.],sm=False)
        add(f"guard_{n}",f"Guard over the side frame, {n}, carbon laminate painted grey",PAINT,m,sm=False,crease=35)
    pane=FT.bend(FT.prism(FT.rect(*PANE,45,187,12.5),[(-1.95,.3),(-1.65,0),(-1.1,0)])+FT.prism(FT.rect(*PANE,40.6,182.6,10.3),[(-1.2,0),(.05,0),(.3,.25)]),W_); both("guard_pane","Clear pane of the guard, bonded","glass",pane)
    both("pane_bond","Elastic adhesive under the guard's pane","silicone_dark",FT.bend(FT.prism(FT.rect(*PANE,44.6,186.6,12.3).difference(FT.rect(*PANE,41.4,183.4,10.7)),[(-1.06,0),(-.99,0)]),W_))
    import sideframe as SFR; ip=[SFR.window(FT.rect(PANE[0],z,40,48,10)).buffer(-.25) for z in(267.,345.,401.)]; w3=FT.bend(FT.prism(FT.uni(ip),[(.3,.25),(.55,0),(2.3,0)])); both("window_pane","Clear pane in the frame's window, flush, so that the duct keeps one smooth wall","glass",w3)
    ib=[SFR.window(q).buffer(.5).difference(SFR.window(q).buffer(-.245)) for q in(FT.rect(PANE[0],z,40,48,10) for z in(267.,345.,401.))]; ib=FT.bend(FT.prism(FT.uni(ib),[(.6,0),(2.25,0)]))
    for n,b_ in(("left",ib),("right",FT.flip(ib))): b_=b_-solids("frame",[(-60.,20.),(30.,60.),(250.,430.)],("frame_"+n,))[0]; add("window_bond_"+n,"Elastic adhesive round the pane in the frame's window, "+n,"silicone_dark",many([t for t in b_.decompose() if t.volume()>.5]),sm=False)
    # studs and quarter turn
    gs=SF.gap(130.)-1.75; st=turned([(0,-4.6),(1.23,-4.6)]+[q for z in np.arange(-4.5,-.9,.5) for q in((1.49,float(z)+.25),(1.23,float(z)+.5))]+[(1.2,-.3),(1.2,.06),(2.2,.06),(2.2,gs),(3.9,gs+.05),(3.9,gs+.95),(3.7,gs+1.15),(1.5,gs+1.15),(1.5,gs+.3),(0,gs+.3)])-Pos(0,4.9,gs+.6)*Box(9,3,2)-Pos(0,-4.9,gs+.6)*Box(9,3,2);      # 4.6 of thread; two flats for a key
    pl=lambda x,z,s,off=0.:FTplace(x,z,s,off)
    K.add("guard_stud","Headed stud M3, the guard's keyhole slides on it","steel",st,at=[pl(a,b,s) for s in(1,-1) for a,b in SF.GUARD_STUDS])
    K.add("joint_cap_screw","Countersunk screw M2 x 3.6, holds a touch guard in the guard","steel_black",screw(2,3.6,"flat"),at=[out_at(a,b,s_) for s_ in(1,-1) for nm in("knee","ankle") for a,b in JOINT_SCREWS[nm]])
    g=SF.gap(tz); K.add("guard_turn","Quarter-turn stud of the guard with its cross pin","steel_black",turned([(0,-9.),(2.2,-9.),(2.4,-8.8),(2.4,g+.6),(4.9,g+.6),(4.9,g+1.7),(4.7,g+1.9),(0,g+1.9)])-Pos(0,0,g+1.2)*Box(5.4,1.1,2)+Pos(0,0,-7.6)*Rot(90,0,0)*cyl(.75,8.6,-4.3),at=[pl(tx,tz,s) for s in(1,-1)])
def FTplace(x,z,s,off=0.):
    e=.05; W=L.width_at; n=np.array([-(W(x+e,z)-W(x-e,z))/2/e,1,-(W(x,z+e)-W(x,z-e))/2/e]); n/=np.linalg.norm(n); return on_axis((x-n[0]*off,s*(W(x,z)-n[1]*off),z-n[2]*off),(n[0],s*n[1],n[2]),(0,0,1))
# the slot that takes the rubber rim of the knee drive's gaiter: its inner line (x, |y|) is the drive owner's; free height 1.7, 2.9 deep, lips 1.55 below and above
GL=[(-4.5,0),(-4.5,8.1),(-12.9,16.5),(-15.5,32.5),(-28.,31.3),(-37.5,28.),(-44.5,23.5),(-48.5,21.5),(-58.,21.5),(-62.5,18.),(-65.3,10.),(-66.,0)]; GZ=(421.6,423.15,424.85,426.4)
GO=sg.Polygon(GL+[(x,-y) for x,y in GL[1:-1][::-1]]); GBOSS=(-18.6,33.4); half=lambda x0,x1,y0=-60.,y1=60.:sg.box(x0,y0,x1,y1)
def hollow(z,edge,free):
    """the leg's hollow at height z: `edge` inside the outline behind the frames, `free` inside it between them"""
    c,a,b=L.env(z); q=lambda o:sg.Polygon([(c+(a-o)*copysign(abs(cos(t))**(2/L.P),cos(t)),(b-o)*copysign(abs(sin(t))**(2/L.P),sin(t))) for t in np.linspace(0,2*pi,481)[:-1]]).buffer(0); f=FT.fx(z,-1)
    return q(edge).intersection(half(-120,f-.4)).union(q(free))
def up_(p,z0,z1): return FT.add([m3.CrossSection([np.array(sg.polygon.orient(t,1.).exterior.coords)[:-1]]+[np.array(i.coords)[:-1] for i in sg.polygon.orient(t,1.).interiors]).extrude(z1-z0).translate((0,0,z0)) for t in FT.polys(p)])
def slotted(p,web=None):
    """the body p round the opening, with the slot in it; web: a thinner floor that closes the way to the walls"""
    o=GO; m=up_(p.difference(o.buffer(.3)),GZ[0],GZ[3])+up_(p.difference(o),GZ[0]+.3,GZ[3]-.3)-up_(o.buffer(2.9,join_style=2),GZ[1],GZ[2])-up_(o.buffer(.3),GZ[1]-.5,GZ[2]+.5)-up_(o.buffer(.6),GZ[1]-.2,GZ[2]+.2); return m+up_(web.difference(o),GZ[0],GZ[1]) if web else m
def gaiter_seat():
    rear=hollow(421.6,2.05,6.95).intersection(hollow(426.4,2.1,6.95)).difference(GO).intersection(half(-120,-49.)).difference(half(-54.,-40,35.1,60).union(half(-54.,-40,-60,-35.1)));      # it makes room for the frames' lugs of the calf shell's screws
    m=slotted(rear.intersection(GO.buffer(4.4,join_style=2)),rear)
    add("gaiter_seat_back","Seat of the knee drive's gaiter in the calf shell, slot open to the inside","nylon",m,sm=False)
    pack=FT.uni([half(-.7,60,-14.1,14.1),half(-7.,60,14.,60.),half(-7.,60,-60.,-14.)]); bar=FT.uni([GO.buffer(6.,join_style=2),half(-10.,-7.,20.,32.9),half(-10.,-7.,-32.9,-20.)]).difference(GO).intersection(half(-14.7,0,-32.9,32.9)).difference(pack); m=slotted(bar)
    for q in(1,-1):
        y0=lambda a,b:(min(q*a,q*b),max(q*a,q*b)); (a0,a1),(b0,b1),(c0,c1)=y0(32.45,34.4),y0(28.5,34.4),y0(28.5,32.8)
        m=m+up_(FT.rnd(sg.box(-21.,a0,-9.,a1).union(sg.box(-14.4,b0,-9.,b1)),.8),GZ[0]-1.5,GZ[0]-.1)+up_(sg.box(-14.4,c0,-9.,c1),GZ[0]-1.,GZ[0]+.2)
    m=m+up_(FT.uni([sg.Point(GBOSS[0],q*GBOSS[1]).buffer(.8) for q in(1,-1)]),GZ[0]-.2,GZ[0]+.6)      # its two tongues slide under the collars and snap in with a stud; the pack in front of it then keeps it there
    add("gaiter_bar","Bar between the fan collars, front part of the gaiter's seat","nylon",m,sm=False)
    line=sg.LineString([(-7.,-32.9),(-7.,-14.),(-.7,-14.),(-.7,14.),(-7.,14.),(-7.,32.9)]); lip=line.buffer(1.,cap_style=2,join_style=2).intersection(pack)
    add("gaiter_bar_lip","Soft lip of the bar against the battery's back","silicone_dark",up_(lip,423.3,424.7),sm=False)
def pads():
    """foam beside the battery, from the fan collars forward to the battery cover, and a strip in that cover: they close the hollow before the fans against the open room at the knee"""
    z0,z1=423.1,429.6; zm=426.5; c,a,b=L.env(zm); q=lambda o:sg.Polygon([(c+(a-o)*copysign(abs(cos(t))**(2/L.P),cos(t)),(b-o)*copysign(abs(sin(t))**(2/L.P),sin(t))) for t in np.linspace(0,2*pi,481)[:-1]]).buffer(0); fr=FT.fx(zm,1)
    p=q(2.3).intersection(half(-8.,fr+.3)).union(q(1.55).intersection(half(fr+.2,60))).difference(half(-60,60,-30.7,30.7)).union(q(2.3).intersection(half(-12.,-7.9)).difference(half(-60,60,-33.05,33.05)))      # its rear end lies on the front wall of the fan's chimney
    box=[(-13.,40.),(30.,50.),(z0-.2,z1+.2)]; hard=solids("frame",box)+solids(None,box,OWN["pads"])+[m3.Manifold.cube((q_[1]-q_[0],q_[3]-q_[2],q_[5]-q_[4])).translate((q_[0],q_[2],q_[4])) if len(q_)==6 else m3.Manifold.cylinder(q_[4]-q_[3],q_[2],q_[2],48).translate((q_[0],q_[1],q_[3])) for v_ in cable_room.PAD_CUT.values() for q_ in v_]; assert sum(m.volume() for m in hard)>1000,"the frames' meshes are missing"
    for d,n in((1,"left"),(-1,"right")):
        m=up_(p.intersection(half(-20,60,0,60) if d>0 else half(-20,60,-60,0)),z0,z1)-up_(half(-8.1,-5.9,-33.,33.),z0-1,z1+1)
        for h in hard: m=m-h
        add("pack_pad_"+n,"Foam beside the battery's top, cut to fit round frame, lever and cables, "+n,"foam",max(m.decompose(),key=lambda t:t.volume()),sm=False)
    add("pack_strip","Soft strip in the battery cover, lies on the battery's front","silicone_dark",wrap(plate(rect(2*(u_front(428.3)),427.2,429.4,.4),-2.2,-1.85),skin(1),1.4),sm=False)
def solids(M,box,only=None):
    """pieces that reach into the box (x, |y|, z), as solids: the frame's from its packed mesh (it is drawn before the covers), with M left empty this run's own"""
    R=[]
    if M: Z=np.load(os.path.join(HERE,"mesh",M+".npz")); PA=json.load(open(os.path.join(HERE,"out",M+".json")))["parts"]
    else: PA=[K.P[k] for k in only]; Z={k+":"+n:a for k in only for n,a in zip("vnf",K.P[k]["_"])}
    for q in PA:
        k=q["id"]
        if k+":v" not in Z or only and k not in only: continue
        V=Z[k+":v"]; V=V/1000. if V.dtype.kind=="i" else V.astype(float); s_=None
        for t in np.array(q["T"]).reshape(-1,3,4):
            W=V@t[:,:3].T+t[:,3]; lo,hi=W.min(0),W.max(0); ay=(0. if lo[1]*hi[1]<0 else min(abs(lo[1]),abs(hi[1]))),max(abs(lo[1]),abs(hi[1]))
            if lo[0]>box[0][1] or hi[0]<box[0][0] or ay[0]>box[1][1] or ay[1]<box[1][0] or lo[2]>box[2][1] or hi[2]<box[2][0]: continue
            if s_ is None:
                U,n=np.unique(np.round(V,3),axis=0,return_inverse=True); F_=n.reshape(-1)[Z[k+":f"].astype(int)]; F_=F_[(F_[:,0]!=F_[:,1])&(F_[:,1]!=F_[:,2])&(F_[:,0]!=F_[:,2])]; s_=m3.Manifold(m3.Mesh(U.astype("f4"),F_.astype("u4")))
                if s_.status()!=m3.Error.NoError: print("   not closed, left out of the pads' cut:",M,k); break
            R.append(s_.transform(t))
    return R
def collar_seal(collar,out,side="left",gd=None):
    """foam on the collar's outer edge: closes fan box and chimney against the frame's inside and, in the window, against its pane; else the fan sucks its own air back"""
    band=out.buffer(-.08).difference(out.buffer(-1.05)); fr=solids("frame",[(-60.,0.),(20.,60.),(370.,460.)],("frame_"+side,))[0]; fr=fr if side=="left" else FT.flip(fr); assert fr.bounding_box()[1]>0
    rear=band.difference(FT.profile().buffer(.35)).intersection(sg.box(-80,NOTCH[3][0]+.5,-20,480)); m=FT.bend(FT.prism(band.intersection(FT.profile().buffer(-.3)),[(2.,0),(12.,0)])).refine_to_length(3.)+(FT.bend(FT.prism(rear,[(.1,0),(4.1,0)]),side_tools())+FT.bend(FT.prism(band.intersection(sg.box(-80,NOTCH[3][0]+.5,-20,480)).difference(FT.profile().buffer(-.3)),[(-.4,0),(8.,0)]))-gd).refine_to_length(3.)
    for t in(.3,2.3,4.3,6.3): m=m-fr.translate((0,t,0))
    m=m-collar; q=sorted(m.decompose(),key=lambda t:-t.volume()); print("collar seal bodies",[(round(t.volume(),1),np.round(t.bounding_box(),1).tolist()) for t in q][:4]); q=[t for t in q if t.volume()>2.]; return q if side=="left" else [FT.flip(t) for t in q]
def u_front(z,y=30.6): c,a,b=L.env(z); return float(np.interp((y+.5)/b,YT[int(round(z-60))],UG))      # the pattern's u where the battery's side meets the cover
def collars():
    """leads the fan's air up inside the frame and round its rear edge into the guard; also holds the fan"""
    fx_,fy,fz=SF.FAN; big=sg.box(-75,360,30,480); ring_=sg.box(fx_-21.4,fz-21.4,fx_+21.4,fz+21.4).buffer(0); zz=np.linspace(fz+15,458.5,24)
    chim=sg.Polygon([(FT.fx(z,-1)-7.4,z) if z>428.6 else (fx_-21.4,z) for z in zz]+[(-11.5 if z<436 else -11.5-(z-436)*.25,z) for z in zz[::-1]]); chim=FT.rnd(chim,2.,2.)
    keepin=FT.bend(FT.prism(PFc:=FT.profile().buffer(-.3),[(6.8,0),(40,0)])); behind=FT.bend(FT.prism(big.difference(FT.profile().buffer(.3)),[(4.75,0),(40,0)]))+FT.bend(FT.prism(sg.box(-75,NOTCH[3][0]+.4,-20,470).difference(FT.profile().buffer(.3)),[(.35,0),(4.6,0)]),side_tools())+FT.bend(FT.prism(sg.box(-75,NOTCH[3][0]+.4,-20,470).difference(FT.profile().buffer(.3)),[(-.6,0),(40,0)]))            # inside the frame; behind its edge inside the calf shell; and, where the shell is cut away, right out to the guard
    room=keepin+behind; f_=sg.box(fx_-20.15,fz-20.15,fx_+20.15,fz+20.15); y=lambda p,a,b:FT.add([m3.CrossSection([np.array(sg.polygon.orient(q,1.).exterior.coords)[:-1]]+[np.array(sg.polygon.orient(q,1.).interiors[k].coords)[:-1] for k in range(len(q.interiors))]).extrude(b-a).transform(np.array([[1,0,0,0],[0,0,1,a],[0,1,0,0]],float)) for q in FT.polys(p)])
    box_=(y(ring_.difference(f_),fy-7.3,60.)^room)+(y(ring_.difference(sg.box(fx_-18.4,fz-18.4,fx_+18.4,fz+18.4)),fy+7.6,fy+8.4)^room)                                                # four walls round the fan, a stop in front of it
    dep=lambda z:np.interp(z,[414,436,446,458.5],[14.6,14.,12.6,8.2]); back=FT.prism(chim,[(0,0),(1.,0)]); back=back.refine_to_length(2.).warp_batch(lambda q:np.c_[q[:,0],np.maximum(FT.Wv(q[:,0],q[:,1],dep(q[:,1])+q[:,2]),21.6-q[:,2]),q[:,1]])
    wall_=FT.bend(FT.prism(chim.difference(chim.buffer(-1.1)),[(-9,0),(20,0)])).refine_to_length(2.5); shell_=FT.prism(chim,[(0,0),(1,0)]).refine_to_length(2.).warp_batch(lambda q:np.c_[q[:,0],np.maximum(FT.Wv(q[:,0],q[:,1],np.where(q[:,2]>.5,dep(q[:,1])+.5,-9.)),21.1),q[:,1]])
    top_=(wall_^room)^shell_; m=box_-y(sg.box(fx_-20.15,fz+18,-12.6,fz+23),fy+8.,60.)+(back-y(sg.box(fx_-21.4,350,fx_+21.4,fz+21.4),0,60.))+(top_-y(f_.union(sg.box(fx_-20.3,fz,-12.6,fz+22.6)),fy-9.,60.))
    m=m-y(sg.box(-6.5,350,0,440),0,31.4); lips=[y(sg.box(fx_-9,fz+q*20.2-.9,fx_+9,fz+q*20.2+.9).intersection(ring_),fy-8.6,fy-7.55) for q in(1,-1)]; m=m+FT.add(lips)
    # the rear screw goes through into the air duct's lug, the front one holds in the collar; two holes for the duct's studs
    for i,(a,b) in enumerate(SF.COLLAR_SCREWS): m=m+(put(lathe([(0,-6.65),(3.,-6.65),(3.,-13.5-2.3*(i==0)),(0,-13.5-2.3*(i==0))],32),FTplace(a,b,1))^room)
    m=m-many([put(lathe([(0,0),(q,0),(q,-t),(0,-t)],24),FTplace(a,b,1)) for (a,b),q,t in zip(SF.COLLAR_SCREWS,(1.4,1.05),(17.,12.6))])-many([m3.Manifold.cylinder(3.,1.15,1.15,20).translate((q,26.,372.)) for q in(-46.4,-8.9)]); cp=GO.buffer(4.5,join_style=2).difference(GO).intersection(half(-48.8,-15.,0,60)); web=hollow(422.5,2.05,6.95).difference(GO).intersection(half(-48.8,-15.,30.,60).union(half(-15.1,-7.2,33.1,60)).union(half(-48.8,-30,20,60))).difference(half(-49,-47.6,38.7,60))      # the slot for the sleeve's hem, and a floor beside the chimney that carries it
    inner=FT.prism(chim.buffer(-1.1),[(0,0),(1,0)]).refine_to_length(2.).warp_batch(lambda q:np.c_[q[:,0],np.where(q[:,2]<.5,60.,np.maximum(FT.Wv(q[:,0],q[:,1],dep(q[:,1])),21.6)),q[:,1]])      # the chimney's inside: no floor in it, it is the fan's way out
    m=m+slotted(cp)+(up_(web,GZ[0],GZ[1])-inner); m=m-up_(sg.Point(*GBOSS).buffer(1.),GZ[0]-1,GZ[0]+.8)
    gd=solids(None,[(-80.,40.),(20.,70.),(400.,480.)],("guard_left",))[0]
    for t in range(9): m=m-gd.translate((0,-.25,-t))-gd.translate((.25,0,-t))      # clear of the guard while it is slid up
    q=sorted(m.decompose(),key=lambda t:-t.volume()); print("collar bodies",[round(t.volume()) for t in q][:6]); both("fan_collar","Fan collar and chimney, black polyamide","nylon",q[0]); e=[collar_seal(q[0],ring_.union(chim).buffer(0),d,gd) for d in("left","right")]; both("collar_seal","Foam edge of the fan collar, closes it against frame and window pane","foam",(many(e[0]),many(e[1])))
    K.add("collar_screw","Countersunk screw M2.5 x 10, holds the fan's collar","steel_black",screw(2.5,10,"flat"),at=[FTplace(*SF.COLLAR_SCREWS[1],s,.15) for s in(1,-1)])
    K.add("duct_screw","Countersunk screw M2.5 x 20, holds collar and air duct together on the frame","steel_black",screw(2.5,20,"flat"),at=[FTplace(*SF.COLLAR_SCREWS[0],s,.15) for s in(1,-1)])
def iso(f,o,h):
    """the closed surface f = 0 round f > 0 on a grid with first corner o and step h: marching tetrahedra, so it is always closed; f is below 0 on the grid's rim"""
    n=np.array(f.shape); st=np.array([n[1]*n[2],n[2],1]); q=f.reshape(-1); c=np.ones(n-1,bool); a=np.zeros(n-1,bool)
    for i in np.ndindex(2,2,2): b=f[i[0]:n[0]-1+i[0],i[1]:n[1]-1+i[1],i[2]:n[2]-1+i[2]]>0; a|=b; c&=b
    base=np.stack(np.nonzero(a&~c),1)@st; E=[]; import itertools
    for p in itertools.permutations(range(3)):
        ev=sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2==0; v=np.stack([base,base+st[p[0]],base+st[p[0]]+st[p[1]],base+st.sum()],1); g=q[v]>0; code=g@np.array([1,2,4,8])
        for k in range(1,15):
            I=[i for i in range(4) if k>>i&1]; O=[i for i in range(4) if not k>>i&1]; w=v[code==k]
            if not len(w): continue
            T=[[(I[0],O[0]),(I[0],O[1]),(I[0],O[2])]] if len(I)==1 else [[(I[0],O[0]),(I[1],O[0]),(I[2],O[0])]] if len(I)==3 else [[(I[0],O[0]),(I[0],O[1]),(I[1],O[1])],[(I[0],O[0]),(I[1],O[1]),(I[1],O[0])]]
            C=np.array([[0,0,0],[1,0,0],[1,1,0],[1,1,1]],float); P=[(C[i]+C[j])/2 for i,j in T[0]]; up=np.dot(np.cross(P[1]-P[0],P[2]-P[0]),C[O].mean(0)-C[I].mean(0))>0
            for t in T: E.append(np.stack([np.sort(np.stack([w[:,i],w[:,j]],1),1) for i,j in (t if up==ev else t[::-1])],1))
    E=np.concatenate(E); u,F=np.unique(E.reshape(-1,2)@np.array([q.size,1]),return_inverse=True); i,j=u//q.size,u%q.size; t=np.clip(q[i]/(q[i]-q[j]),.02,.98)[:,None]; co=lambda k:np.stack(np.unravel_index(k,f.shape),1)*h+np.array(o); V=co(i)*(1-t)+co(j)*t
    m=m3.Manifold(m3.Mesh(V.astype("f4"),F.reshape(-1,3).astype("u4"))); assert m.status()==m3.Error.NoError,m.status(); return m
def ducts():
    """the air's way from the cooling plate's upper edge to the two fans, one moulded piece on each fan collar, closed by foam against frames, panes, battery and ring. Left it takes the whole room beside the knee motor; right the cables have the room behind their hose, so there the air has the lane in front of it; behind the battery the two sides are one room.
    K is the space that stays outside: the knee drive's sweep (v2/duct_room.json) with 1.0 of air and what lies under the floors; the wall is 0.8 on K's surface"""
    from scipy import ndimage as nd; h=.5; X,Y,Z=np.arange(-52,9,h),np.arange(-1.5,52,h),np.arange(265.,424.1,h); x,y,z=X[:,None,None],Y[None,:,None],Z[None,None,:]; ay=np.abs(y); R=json.load(open(os.path.join(HERE,"duct_room.json"))); sg_=lambda b:np.where(b,.5-nd.distance_transform_edt(b),nd.distance_transform_edt(~b)-.5)*h
    def fill(m,b):
        """marks the solid m in the voxels b"""
        lo,hi=m.bounding_box()[:3],m.bounding_box()[3:]
        for k in np.nonzero((Z>lo[2])&(Z<hi[2]))[0]:
            for q in m.slice(float(Z[k])).to_polygons():
                i=np.nonzero((X>q[:,0].min())&(X<q[:,0].max()))[0]; j=np.nonzero((Y>q[:,1].min())&(Y<q[:,1].max()))[0]
                if len(i) and len(j): b[i[0]:i[-1]+1,j[0]:j[-1]+1,k]^=shapely.contains_xy(sg.Polygon(q),*np.meshgrid(X[i],Y[j],indexing="ij"))
    import shapely; box=lambda *q:m3.Manifold.cube([q[2*i+1]-q[2*i] for i in range(3)]).translate([q[0],q[2],q[4]]); BOX=[(-60.,10.),(0.,60.),(248.,425.)]; HARD=[(.35,40,-31.2,31.2,286.,431.),(-6.,1.,-31.,31.,349.2,360.7),(-6.,1.,15.,31.,349.,431.),(-6.,1.,-31.,-15.,349.,431.),(5.2,17.,-29.7,29.7,266.,272.4),(8.5,10.1,-27.5,27.5,172.,272.4),(.2,12.4,10.,26.,286.9,291.),(.2,12.4,12.2,26.,283.2,287.)]      # battery's back with its two pockets, the boards' tray, the main board, the battery's socket: agreed numbers
    for d,s in(("left",1),("right",-1)):
        T_=np.array(R[d]); S=T_[np.clip(np.round(X-R["x0"]).astype(int),0,T_.shape[0]-1)][:,np.clip(np.round(Z-R["z0"]).astype(int),0,T_.shape[1]-1)]; far=nd.distance_transform_edt(~(ay<S[:,None,:]))*h
        side=[m if s>0 else FT.flip(m) for m in solids("frame",BOX,("frame_"+d,"ring_mid","rear_wall"))]; own=[m if s>0 else FT.flip(m) for m in solids(None,BOX,("window_pane_"+d,"fan_collar_"+d))]; hard=[box(*b) for b in HARD]; O=np.zeros((len(X),len(Y),len(Z)),bool)
        for m in side+own+hard: b=np.zeros_like(O); fill(m,b); O|=b
        sO=sg_(O); B=((ay<11.6)&(z<363.))|((z<270.6)|((x<-16.5)&(z<326)) if s>0 else (z<363.))|((x<-49.3)&(z<372))|((x<-48.4)&(z>=372))|((z>415.8)&(x<-11.6))|(z>420.4)
        K_=nd.gaussian_filter(sg_((far<1.45)|B),1.); K_=np.minimum(K_,far-1.1); e=sO if s<0 else np.minimum(sO,np.broadcast_to(y+.4,O.shape)); r=np.ones(O.shape)*9; r[[0,-1]]=-1; r[:,[0,-1]]=-1; r[:,:,[0,-1]]=-1; m=iso(np.minimum.reduce([K_,.8-K_,sO-.95,r]),(X[0],Y[0],Z[0]),h)
        band=up_(GO.buffer(2.6,join_style=2),418.8,422); inbox=box(-60,-5.2,21.7,60,372.5,416.6)
        cut_=inbox+box(-70,20,-60,.6,200,500)+(box(-10.6,20,-60,60,418.9,424)-band)+(box(3.4,20,0,14,200,287)+box(4.1,20,0,60,200,287) if s>0 else box(-8.2,20,31.4,60,355,368))+box(-13.,-10.,36.8,60,416.1,424)
        if s>0: cut_=cut_+box(-3.2,20,0,16.,272.25,281.6)+box(-3.2,20,13.7,32.6,269,272.4)+box(-39.5,-31.,34.9,60,325,328)      # where the loom's ways cross: three wires under the battery, the pack's leads through the floor, the release sheath through the upper floor; slit foam instead
        m=m-cut_; m=max(m.decompose(),key=lambda t:t.volume()); a_,b_=SF.COLLAR_SCREWS[0]; lug=put(lathe([(0,-16.),(2.6,-16.),(2.6,-20.6),(0,-20.6)],32),FTplace(a_,b_,1)); c_=lug.bounding_box(); arm=m3.Manifold.batch_hull([lug,box(c_[0]+.4,c_[3]-.4,20.2,21.4,415.1,415.7)])-box(-60,0,21.5,60,400,416.1)-box(-60,0,0,60,421.4,440)
        tab=FT.add([box(q0,q1,yy,29.,371.5,372.7)-iso(np.minimum(np.where(far<1.4,.3,-.3),r),(X[0],Y[0],Z[0]),h)+m3.Manifold.sphere(1.,20).scale((1.,1.,.6)).translate((qm,26.,372.7)) for q0,q1,qm,yy in((-48.9,-44.4,-46.4,17.),(-10.9,-7.,-8.9,8.))]); K0=iso(np.minimum(np.where(far<1.,.3,-.3),r),(X[0],Y[0],Z[0]),h)      # two tongues under the collar's floor with a stud each, and the lug that the collar's rear screw pulls on
        fc=own[-1]; m=(m+(arm+tab-K0-fc.translate((0,-.3,0))-fc.translate((0,0,-.3))-fc.translate((0,0,.2))-fc))-put(lathe([(0,-10.),(1.02,-10.),(1.02,-22.),(0,-22.)],24),FTplace(a_,b_,1)); q=sorted(m.decompose(),key=lambda t:-t.volume()); print("duct",d,"bodies",[round(t.volume(),1) for t in q][:6]); m=q[0].simplify(.02)
        f=iso(np.minimum.reduce([K_+.45,far-1.,1.25-K_,1.1-e,e+.3,r]),(X[0],Y[0],Z[0]),h)-box(-47.2,-6.8,22.65,60,374.3,414.7)-(box(-10.6,20,-60,60,418.9,424)-band)-box(-60,20,-60,60,421.7,430)-box(-13,-9,38.,60,416.2,424)-box(-60,-5.2,23.4,60,374.4,416.2)-box(-10.6,20,38,60,415,424)
        lid=(up_(GO.buffer(5.2,join_style=2).difference(GO.buffer(2.65,join_style=2)).intersection(half(-14.2,-1.2,0.,34.2).union(half(-14.2,-10.6,34.,37.7))),418.9,421.75)-box(-10.6,20,0,60,400,419.4)-box(-21.1,-8.9,28.4,34.5,420.1,421.8)-box(-10.,-6.9,0,60,421.6,423)-K0); f=f+lid      # between the duct's lid and the gaiter's bar that comes down on it
        slit=iso(np.minimum.reduce([K_+.3,far-1.,1.1-K_,sO+.2,r]),(X[0],Y[0],Z[0]),h)
        if s>0: f=(f-box(3.3,20,10.6,60,265,276.3)-box(3.3,20,-2,10.6,265,287))+box(3.2,5.5,10.6,13.3,270.,276.3)+box(3.9,5.4,10.6,60,270.,272.2)+box(5.3,8.7,29.6,60,270.,272.4)+(slit^(box(-3.4,4.2,0,16.2,272.05,281.8)+box(-3.4,4.2,13.5,32.8,268.,273.)+box(-39.7,-30.8,34.7,60,324.,329.)))
        else:
            f=f-box(-8.2,20,31.8,60,355,368)-box(-60,20,-60,.75,266,424); rod=lambda R_,T_: m3.Manifold.batch_boolean([m3.Manifold.batch_hull([m3.Manifold.cylinder(.1,R_,R_,40).translate((xa,ya,za)) for xa,ya,za in(p_,q_)]) for p_,q_ in zip(T_,T_[1:])],m3.OpType.Add); hose=rod(3.3,cable_room.TRUNK); tape=(rod(4.15,cable_room.TRUNK)-rod(3.42,cable_room.TRUNK))^FT.add([box(-20,20,20,60,a_,b_) for a_,b_ in cable_room.TAPE]); add("hose_tape","Foam tape wound round the cable hose where it stands in the right air duct","foam",FT.flip(tape),sm=False,crease=40); f=f+(box(-3.,2.4,31.,60,299.,364.7)+(box(-8.6,2.4,31.,60,362.5,364.7)-K0)+box(-3.,5.2,31.,60,296.2,299.5)+box(3.,7.6,31.,60,291.5,299.5)+box(4.6,13.,31.,32.7,286.1,293.9)-hose-tape)
        edge=m3.Manifold.extrude(m3.CrossSection([[(25.1,250.9),(45,250.9),(45,272.4),(27.55,272.4),(27.5,270),(27.35,268),(27.2,265.5),(27.05,262),(26.7,256),(26.5,254),(26.3,252.6),(25.1,251.9)]]),3.9).transform(np.array([[0,0,1,8.5],[1,0,0,0],[0,1,0,0]],float))      # along the main board's side edge
        f=f+(edge+(box(8.5,12.4,30.4,60,272.3,282.5) if s<0 else m3.Manifold()))
        for g in side: f=f-g
        for g in own[:1]: f=f-FT.flip(FT.flip(g))
        keep_=FT.bend(FT.prism(sg.box(-60,240,30,430),[(1.,0),(60,0)])).refine_to_length(3.); f=(f^keep_)-m-solids_union(hard[6:])-box(5.15,8.45,0,29.75,266,272.45)
        for g in own[1:]: f=f-g
        q=sorted(f.decompose(),key=lambda t:-t.volume()); print("  foam bodies",[(round(t.volume(),1),np.round(t.bounding_box(),1).tolist()) for t in q][:12]); f=many([t for t in q if t.volume()>1.5]).simplify(.02)
        back=(lambda t:t) if s>0 else FT.flip; add("air_duct_"+d,"Air duct from the cooling plate to the fan, moulded, sits on the fan's collar, "+d,"nylon",back(m),sm=False,crease=40); add("duct_foam_"+d,"Foam on the air duct's edge, "+d,"foam",back(f),sm=False,crease=40)
    b=box(5.5,10.4,-30.4,13.2,272.3,276.4)-box(4.,12.,1.8,6.2,270,280)
    for g in solids("frame",BOX,("ring_mid","frame_right")): b=b-g
    add("beam_foam","Foam between the boards' tray and the ring under the battery","foam",many([t for t in b.decompose() if t.volume()>5.]),sm=False)
    g=box(23.1,25.3,-23.1,23.1,248.5,251.5)
    for q in((23.,23.85,-2.3,6.3,244.,253.),(23.,24.,4.7,9.2,247.,252.8),(23.,24.8,7.7,10.6,250.,253.),(23.,23.85,-5.6,-4.2,250.4,251.4)): g=g-box(*q)
    add("plate_strip","Foam strip across the cooling plate, between the plate and the knee motor's board","foam",g,sm=False)      # else the ankle motor's air rises between board and plate past the air wall; the pockets are for the small parts on that side of the board
    g=box(6.4,8.45,13.2,24.35,270.4,272.45)-box(8.1,9,13,20.6,270.,271.9)-box(6.7,9,15.,19.1,270.,271.95); add("tray_strip","Foam strip between the tray's upper lip and the main board's edge, left","foam",g,sm=False)
solids_union=lambda q:m3.Manifold.batch_boolean(list(q),m3.OpType.Add)
def vents():
    """every opening of the skin and every narrow place on the air's one way, in its order: for the flow solver"""
    G=[]; o=lambda id,part,at,out,a,air,**k:G.append(dict(id=id,part=part,at=[round(float(v),1) for v in at],out=out,area_mm2=round(float(a)),air=air,**k)); u=np.linspace(-60,60,241); z=np.full(241,INLET[0]+.5)
    h=np.maximum(3.6*broad(u,z)-W+DIP*broad(u,z)*float(_st((160.5-146)/13.)),0); o("shin_inlet","covers/shell_fl",skin(1)(np.array([[0,160.,-1.]]))[0],[0,0,1],np.trapezoid(h,u),"in",note="behind the shin's lower edge, opens downwards; the filter foam stands across it")
    for s_,n in((1,"left"),(-1,"right")):
        o(f"fan_out_{n}","covers/fan_collar_"+n,(FT.fx(443,-1)-2,s_*(FT.Wv(FT.fx(443,-1)-2,443)+2),443),[0,s_,0],(NOTCH[3][1]-NOTCH[3][0])*4,"inside",note="round the frame's rear edge into the guard")
        o(f"guard_duct_{n}","covers/guard_"+n,(-12,s_*(L.width_at(-12,334)+2),334),[0,0,-1],4*60,"inside",note="4 deep, one way down")
        o(f"duct_out_{n}","covers/shell_ca",(FT.fx(204,-1)-4,s_*FT.Wv(FT.fx(204,-1)-4,204,2),204),[-.6,round(-.8*s_,2),0],sum(b-a for a,b in NOTCH[:3])*4,"inside",note="back in to the ankle motor's hollow, in three pieces between the calf shell's screws, z 170 to 246")
    json.dump(dict(note="The air's one way: in at the shin, along the boards' ribs, over the wall between the drives, through the two fans, down between guard and frame, round the ankle motor, out at the heel (foot/heel_skirt, its owner's). at: leg coordinates, mm. out: the way the air goes. Areas are drawn, not solved. Written by v2/covers.py.",in_cm2=round(sum(g["area_mm2"] for g in G if g["air"]=="in")/100,1),out_cm2=round(sum(g["area_mm2"] for g in G if g["air"]=="out")/100,1),vents=G),open(os.path.join(HERE,"vents.json"),"w"),indent=1); [print("  ",g["id"],g["area_mm2"]) for g in G]
def wall():
    """parts the air before the fans from the air behind them. A waved sheet, because the two motors come nearest to each other at different places"""
    zl=lambda x:np.interp(x,*zip(*SF.WALL)); xr=-60.8; X=np.linspace(xr,17.,160); rear=FT.fx(249.5,-1)
    def edge(o):
        d=np.where(X<rear-.3,2.05+o,3.4+o); tong=(X>-30.2+o)&(X<6.2-o)&(np.abs(X+25.9)>4.4+o); return FT.Wv(X,zl(X),np.where(tong,2.5+o,d))
    hard=solids("frame",[(-90.,30.),(0.,60.),(247.4,253.8)],("frame_left","frame_right","rear_wall")); slab=m3.Manifold.cube((120.,140.,6.4)).translate((-90.,-70.,247.4)); OB=FT.uni([sg.Polygon(q) for h_ in hard for t in(h_,FT.flip(h_)) for q in (t^slab).project().to_polygons() if len(q)>2 and np.sum(q[:,0]*np.roll(q[:,1],-1)-np.roll(q[:,0],-1)*q[:,1])>0])
    core=lambda p:next(q for q in FT.polys(p) if q.contains(sg.Point(-40.,0.)))
    def plan(o,x1): k=(X<=x1)&(X>=xr+o); y=edge(o)[k]; return sg.Polygon(np.r_[np.c_[X[k],y],np.c_[X[k][::-1],-y[::-1]]]).buffer(0)
    plan0=plan; plan=lambda o,x1:core(plan0(0.,x1).difference(OB.buffer(.02,join_style=2))).buffer(-o,join_style=2) if o else core(plan0(0.,x1).difference(OB.buffer(.02,join_style=2))); arms=sg.box(-90,-60,.0,60).union(sg.box(-1,25,16.2,60)).union(sg.box(-1,-60,16.2,-25)); S=plan(1.9,16.).intersection(arms); full=plan(0.,16.4).intersection(arms.buffer(.01)); ring_=full.difference(S.buffer(-1.8)).difference(sg.box(-.2,-25.2,30,25.2))
    ex=lambda p,a,b,l=2.:FT.add([m3.CrossSection([np.array(sg.polygon.orient(q,1.).exterior.coords)[:-1]]+[np.array(i.coords)[:-1] for i in sg.polygon.orient(q,1.).interiors]).extrude(b-a).translate((0,0,a)) for q in FT.polys(p)]).refine_to_length(l).warp_batch(lambda q:np.c_[q[:,:2],q[:,2]+zl(q[:,0])])
    sheet=ex(S,-.4,.4); P_=[(x,float(zl(x)),float(L.width_at(x,zl(x)))-3.9) for x in SF.WALL_PEGS]
    fl_=solids("frame",[(-90.,30.),(0.,60.),(247.4,253.8)],("frame_left",))[0]; pg=FT.add([m3.Manifold.cylinder(9.5,1.,-1.,20).transform(np.array([[1,0,0,x],[0,0,1,y-9.5],[0,-1,0,z]],float)) for x,z,y in P_]+[m3.Manifold.cube((5.,5.6,1.9)).translate((x-2.5,y-10.3,z-.95))-fl_-fl_.translate((0,-.15,0))-fl_.translate((0,2.,0)) for x,z,y in P_]); pg=pg+FT.flip(pg)      # each peg stands on a block that ends .15 before the frame
    add("air_wall","Wall between the two drives, waved sheet","plastic_black",sheet+pg,sm=False); add("air_wall_lip","Soft edge of the wall","silicone_dark",ex(ring_,-1.2,1.2)-ex(S.buffer(.02),-.42,.42)-pg,sm=False)
    add("air_wall_foam","Slit foam from the wall to the boards in front of it, the cables lie in it","foam",ex(FT.uni([sg.box(.1,-24.9,16.4,24.9),sg.box(16.3,-24.9,21.25,24.9).difference(sg.box(19.95,-2.7,30,2.7)).difference(sg.box(20.45,16.8,30,19.3)),*[sg.box(20.,min(q*23.2,q*25.2),24.4,max(q*23.2,q*25.2)) for q in LR],*[sg.box(16.35,min(q*24.8,q*30.),18.4,max(q*24.8,q*30.)) for q in LR]]).difference(OB.buffer(-.8,join_style=2)),-1.6,1.6)-solids_union(hard),sm=False)      # it reaches to the back of the knee motor's board (its face at x 21.35, |y| to 23) and past that board's ends to the cooling plate at x 24.5, so that no air of the ankle motor gets round the wall in front; two notches for the parts on the board's back
for g in(shin_lower,shin_upper,brow,calf,shroud,boot,seals,fixings,recess,filter_,gaiter_seat,guards,collars,ducts,pads,wall): stage(g)
follow()
vents(); K.done()

import sizes; sizes.check("covers")
