"""frame: the two side frames, what ties them together, and everything screwed to them. Left (+y) and right (-y).
Outer face = the leg's outline. Sizes are assumed; what the frames bear is worked out in analysis/leg2/frame.py.
Finish: shot peened grey under a thin clear layer, cross members black; then the edges, window rims and the two seat rings are cut bright: "mats" and the array "<id>:m" say which triangle is which.
Goes together: right frame flat; knee/stop_arch (the knee's part, its four screws and two dowels are here), shelf_top on it; ankle block, ankle drive, knee drive, knee head; ring_mid; left frame; from behind bridge_rear and last the rear wall. No cross member goes round a drive.
The side frames' thickness is a map, sideframe.py; the strength model meshes the same map.
How it is made: each big part is drawn flat, in x, z and depth below the outline, with its pockets, chamfers and windows, then bent onto the outline. Bores and bosses are turned about their own straight axes."""
import kit as KIT
from kit import *
import time, manifold3d as m3, shapely.geometry as sg, shapely.affinity as sa
from shapely.ops import unary_union as uni
from skinfix import LUGS,DEEP,x_at,GUARD_STUDS,GUARD_TURN,COLLAR_SCREWS,WALL_PEGS,WALL,CAN_SCREWS,CAN_HOLE,TEMP,on_wall
import sideframe as SFR
K=Kit("frame"); T0=time.time()
def tick(m): print(f"  {time.time()-T0:5.1f} {m}",flush=True)
# ================================================================ tools
ZG=np.arange(50,600,.25); EG=np.array([L.env(z) for z in ZG])
def envv(z): return [np.interp(z,ZG,EG[:,i]) for i in range(3)]
def Wv(x,z,d=0.): c,a,b=envv(z); a=a-d; b=b-d; u=np.clip(np.abs(x-c)/a,0,.9999); return b*(1-u**L.P)**(1/L.P)
def polys(p): return [q for q in getattr(p,"geoms",[p]) if q.geom_type=="Polygon" and q.area>.02]
def rnd(p,r,rc=None):
    """round outer corners by r, inner corners by rc"""
    rc=r if rc is None else rc; q=p.buffer(-r,32).buffer(r,32) if r else p; return q.buffer(rc,32).buffer(-rc,32) if rc else q
def rect(x,z,a,b,r=0,rot=0): q=sg.box(-a/2,-b/2,a/2,b/2); q=q.buffer(-r).buffer(r,24) if r else q; return sa.translate(sa.rotate(q,rot,origin=(0,0)),x,z)
def disk(x,z,r): return sg.Point(x,z).buffer(r,48)
def bar(p,q,w): return sg.LineString([p,q]).buffer(w/2,cap_style=2)
def solid(V,F):
    m=m3.Manifold(m3.Mesh(np.asarray(V,"f4"),np.asarray(F,"u4"))); assert m.status()==m3.Error.NoError,m.status(); return m
def prism(poly,lv,step=2.5):
    """a flat shape between depths, lv = [(depth, how far the edge stands in), ...]: chamfers and radii come from the levels"""
    out=[]
    for p in polys(poly):
        p=sg.polygon.orient(p.simplify(.008),1.).segmentize(step); R=[np.array(r.coords)[:-1] for r in [p.exterior,*p.interiors]]; NN=[]
        for r in R:
            t=np.roll(r,-1,0)-r; t/=np.linalg.norm(t,axis=1)[:,None]; n=np.c_[t[:,1],-t[:,0]]; m=n+np.roll(n,1,0); m/=np.maximum(np.einsum("ij,ij->i",m,m)/2,.35)[:,None]; NN.append(m)
        n=sum(map(len,R)); V=[]; F=[]
        for d,i in lv: V+=[np.c_[r-i*m,np.full(len(r),d)] for r,m in zip(R,NN)]
        for k,s in((0,-1),(len(lv)-1,1)): t=np.array(m3.triangulate([r-lv[k][1]*m for r,m in zip(R,NN)],1e-4))+k*n; F.append(t[:,::-1] if s<0 else t)
        o=0
        for r in R:
            i=np.arange(len(r)); j=(i+1)%len(r)
            for k in range(len(lv)-1): A,C=o+k*n,o+(k+1)*n; F+=[np.c_[A+i,A+j,C+j],np.c_[A+i,C+j,C+i]]
            o+=len(r)
        out.append(solid(np.concatenate(V),np.concatenate(F)))
    return m3.Manifold.batch_boolean(out,m3.OpType.Add) if len(out)>1 else out[0]
def side(m,fine=2.6):
    """bend a flat solid (x,z,depth) onto the left side of the outline"""
    return m.refine_to_length(fine).warp_batch(lambda q:np.c_[q[:,0],Wv(q[:,0],q[:,1],q[:,2]),q[:,1]])
def add(*q): return m3.Manifold.batch_boolean([i for k in q for i in (k if isinstance(k,list) else [k])],m3.OpType.Add)
def lathe(pts,seg=96): p=sg.polygon.orient(sg.Polygon(pts),1.); return m3.CrossSection([np.array(p.exterior.coords)[:-1]]).revolve(seg)
def put(m,loc): return m.transform(np.array(mat34(loc)).reshape(3,4))
def ycone(pts,x,z,seg=96): return lathe(pts,seg).transform(np.array([[1,0,0,x],[0,0,1,0],[0,-1,0,z]],float))                                  # lathe part along y, points (r,y)
def yc(r,y0,y1,x=0,z=0,seg=96): return ycone([(0,y0),(r,y0),(r,y1),(0,y1)],x,z,seg)            # straight cylinder along y
def drill(r,l): return lathe([(0,0),(r,0),(r,l),(0,l)],40)
def finish(m,deg=33):
    """mesh with normals: smooth within `deg`, exact on the faces that follow the outline"""
    import scipy.sparse as sp
    g=m.to_mesh(); V=np.asarray(g.vert_properties)[:,:3].astype(float); F=np.asarray(g.tri_verts).astype(int); a,b,c=V[F[:,0]],V[F[:,1]],V[F[:,2]]; n=np.cross(b-a,c-a); ar=np.linalg.norm(n,axis=1); k=ar>1e-9; F=F[k]; n=n[k]/ar[k][:,None]
    P=V[F]; un=lambda u:u/np.maximum(np.linalg.norm(u,axis=1),1e-9)[:,None]; ang=np.stack([np.arccos(np.clip(np.einsum("ij,ij->i",un(P[:,(i+1)%3]-P[:,i]),un(P[:,(i+2)%3]-P[:,i])),-1,1)) for i in range(3)],1)
    fc=np.repeat(np.arange(len(F)),3); vi=F.ravel(); C=sp.csr_matrix((np.ones(len(vi)),(np.arange(len(vi)),vi)),(len(vi),len(V))); A=(C@C.T).tocoo(); ok=np.einsum("ij,ij->i",n[fc[A.row]],n[fc[A.col]])>cos(radians(deg)); w=sp.csr_matrix((ang.ravel()[A.col[ok]],(A.row[ok],A.col[ok])),A.shape); N=un(w@n[fc])
    X=V[vi]; s=np.sign(X[:,1]); s[s==0]=1; e=.4; x,z=X[:,0],X[:,2]
    for d in(0.,3.5,6.5):
        on=np.abs(np.abs(X[:,1])-Wv(x,z,d))<.004; q=un(np.c_[-(Wv(x+e,z,d)-Wv(x-e,z,d))/2/e,np.ones(len(x)),-(Wv(x,z+e,d)-Wv(x,z-e,d))/2/e]); q[:,1]*=s; dt=np.einsum("ij,ij->i",q,n[fc]); on&=np.abs(dt)>.985; N[on]=q[on]*np.sign(dt[on])[:,None]
    k=np.round(np.c_[X,N],4); U,inv=np.unique(k,axis=0,return_inverse=True); return U[:,:3].astype("f4"),U[:,3:].astype("f4"),inv.reshape(-1,3).astype("i4")
def addm(id,name,mat,m,at=None,group="shank",why="",mats=None,which=None):
    """as K.add, for a solid made here"""
    assert mat in MATS and id not in K.P; at=[Location()] if at is None else at
    if m.status()!=m3.Error.NoError or m.num_tri()==0: K.bad.append(id+": empty"); return
    big=[q for q in m.decompose() if q.volume()>.5]; m=add(big) if len(big)>1 else big[0]; K.P[id]=dict(id=id,name=name,mat=mat,group=group,why=why,T=[mat34(q) for q in at],solids=len(big),vol_mm3=round(m.volume(),2)); K.P[id]["_"]=finish(m)
    if mats: V,N,F=K.P[id]["_"]; w=which(V,N,F); K.P[id]["mats"]=mats; EXTRA[id+":m"]=w.astype("u1"); a=np.linalg.norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]),axis=1); print("    bare metal: %.1f %% of the skin"%(100*a[w==1].sum()/a.sum()))
    print("   ",id,m.num_tri(),"triangles",len(big),"solid",round(m.volume()/1000,1),"cm3")
EXTRA={}
def flip(m): return m.mirror((0,1,0))
def pair(id,name,mat,m):
    for n,q in(("left",m),("right",flip(m))): addm(f"{id}_{n}",f"{name}, {n}",mat,q)
def textpoly(t,h,x,z,rot=0,back=False):
    """letters as a flat shape; back = to be read from outside on the left side"""
    from matplotlib.textpath import TextPath
    q=sg.Polygon()
    for c in TextPath((0,0),t,size=h*1.37).to_polygons(closed_only=True):
        if len(c)>3: q=q.symmetric_difference(sg.Polygon(c).buffer(0))
    x0,y0,x1,y1=q.bounds; q=sa.translate(q,-(x0+x1)/2,-(y0+y1)/2)
    q=sa.scale(q,-1,1,origin=(0,0)) if back else q; return sa.translate(sa.rotate(q,rot,origin=(0,0)),x,z)
def normal(x,z): e=.05; W=L.width_at; n=np.array([-(W(x+e,z)-W(x-e,z))/2/e,1,-(W(x,z+e)-W(x,z-e))/2/e]); return (n/np.linalg.norm(n)).tolist()
def on_skin(x,z,off=0,s=1): n=normal(x,z); y=L.width_at(x,z); return on_axis((x-n[0]*off,s*(y-n[1]*off),z-n[2]*off),(n[0],s*n[1],n[2]),(0,0,1))   # +Z straight out of the outline, X up the leg
def yax(x,y,z,s=1): return on_axis((x,y,z),(0,s,0),(1,0,0))
def at_y(pts,sides=(1,-1)): return [yax(x,s*y,z,s) for s in sides for x,y,z in pts]
def fx(z,s): c,a,b=L.env(z); return c+s*L.FR*a                                    # front (s=1) or back (s=-1) edge of a frame at height z
# ================================================================ where things are
KT,AT=L.K_TRUN,L.A_TRUN; KA=[radians(30+60*i) for i in range(6)]; BK,BA=12.8,10.4      # radii of the trunnion bosses
circ=lambda c,r:[(c[0]+r*cos(a),c[1]+r*sin(a)) for a in KA]
LOCK=(24.65*cos(radians(262)),500+24.65*sin(radians(262)),45.1)                            # the ring nut's lock screw: place, and height of its head's face
def profile():
    """one line from ankle to knee"""
    p=[(fx(z,1),z) for z in (104,130,160,190,220,250,280,310,340,370,400,430,460,484)]+[(26.2,500),(22.5,513),(13,522.6),(0,526),(-13,523.6),(-24.5,516),(-32.2,503)]
    p+=[(fx(z,-1),z) for z in (484,460,430,400,370,340,310,280,250,220,190,160,135)]+[(-37.6,117),(-34,102.5),(-27,90),(-18,80.6),(-9,75.6),(0,74),(8.6,76.6),(14.6,82.6),(17,91.5)]
    e=Spline(*p,periodic=True); return sg.Polygon([((e@(i/900)).X,(e@(i/900)).Y) for i in range(900)])
PF=profile()
FIX=LUGS                                                                              # cover screws: skinfix.py, shared with the covers
CLIP=[(-1,13.54,-36.41,297.06,-.301,.951,.07),(-1,13.01,-38.39,326.97,-.302,.952,.048),(-1,12.52,-39.81,356.2,-.298,.954,.032),(-1,14.86,-39.9,386.11,-.293,.956,.016),(-1,12.54,-41.11,414.65,-.269,.963,0),
      (1,8.,43.,373.,.14,-.99,.02),(1,9.,43.,422.,.15,-.988,-.03)]      # side, point on the inner face, direction inwards: the list CLIPS of v2/loom.py
CLIP=[(q[0],q[1],q[0]*(L.width_at(q[1],q[3],6.5)),q[3],*q[4:]) for q in CLIP]; CL_IN=lambda s_:[(q[1],q[3]) for q in CLIP if q[0]==s_]; CL_OUT=lambda s_:[(q[1]-q[4]*6.5,q[3]-q[6]*6.5) for q in CLIP if q[0]==s_]
PACK=[h for h in json.load(open(os.path.join(HERE,"ports-boards.json")))["frame_holes"] if "pack" in h["for_"]]                                       # screw, two pins, blades of the pack's socket on ring_mid
EDGE=[tuple(h["at"]) for h in json.load(open(os.path.join(HERE,"ports-boards.json")))["frame_holes"] if h["along"][0]==-1]                                       # M2 threads in the front edges for the boards, along x: their owner writes the places
def clip_loc(q,off): p=np.array(q[1:4]); d=np.array(q[4:]); d=d/np.linalg.norm(d); return on_axis(tuple(p-d*off),tuple(-d),(0,0,1))      # +Z outwards through the frame, origin `off` mm outside the inner face
SLOT=rect(2,451.5,14,36,3); LEVER=[(-3.2,429.9),(2.6,471.6)]; TCAB=(-31.,487.)                                                              # lever slot of the brake release, left frame only
WZ=(267.,345.,401.); WX=-12.; WINDOWS=[(WX,z,40,48) for z in WZ]                            # three equal windows on one line, 9 apart where the drive's trunnion does not stand between them
WIN=[]
for x,z,a,b in WINDOWS:
    w=rect(x,z,a,b,10); t=np.array((cos(radians(52)),sin(radians(52))))*60; r_=w.difference(bar((x-t[0],z-t[1]),(x+t[0],z+t[1]),5.)); WIN+=[rnd(q,4.5,0) for q in polys(r_)]      # one rib, up and forward
WIN=uni([q for q in WIN if q.area>40]); WIN_=uni([rect(*w,10) for w in WINDOWS]); tick("windows")
# what holds each cross member, (x,z) on the skin: flush screws M4 in two rows, 7 mm from the front and from the back edge, all put in from outside; dowels d 3
EF=lambda z:round(x_at(z,1,-7.),2) if False else round(fx(z,1)-7.,2)
EB=lambda z:round(fx(z,-1)+7.,2)
M4=dict(shelf_top=[(EF(432.5)+.8,432.5)],ring_mid=[(EF(289),289.)],bridge_rear=[(-31.5,145.),(-31.5,152.8)])
DOW=dict(shelf_top=[(EF(425.4)+1.6,425.4)],ring_mid=[(EF(283.8)+.6,284.)])
M5=[(7.5,162.5),(-7.5,162.5)]                                                              # the ankle's stop bridge, ankle's owner taps it; its push goes into the ankle's cross bar, not into the screws
M5A=[(18.4,468.4)]; M4A=[(18.,476.5)]; DOA=[(24.1,468.4),(23.6,478.)]; FOOTW=sg.box(24.,462.5,30.4,484.4).difference(sg.box(0,464.4,27.5,481.45))      # the knee arch's feet: a screw M5, over it an M4, dowels d 5; a wall in front of the foot, 3 under the skin; its push goes into the walls round the foot, the screws clamp
PAD=rect(-3.5,161.05,23.,14.1,.8); PADR=sg.box(-45,141.8,-23.5,158.2); REARY=20.4; SHOE=sg.box(5.8,459.3,60,484.4)      # seats of the ankle's bridge (it comes in from the front, faces at |y| 19.8) and of the rear bridge; the arch's foot
A4,AD_=[[q for v in g.values() for q in v] for g in(M4,DOW)]; A4=A4+M4A
CAN=lambda left:CAN_SCREWS if left else []
win=SFR.window(WIN)
# ================================================================ the frames
def pockets(left):
    """inner face: 3 mm deep, corners 3 mm, ribs 2 mm; the metal stays round every bore, screw, clip and window"""
    f=PF.buffer(-2.2).difference(win.buffer(2.)).difference(sg.box(-70,138,60,206)); c=CL_IN(1 if left else -1)
    keep=[disk(*q,4.) for q in GUARD_STUDS]+[disk(*q,4.4) for q in COLLAR_SCREWS+CAN(left)]+([] if left else [disk(*CAN_HOLE,4.2),sg.box(-48,324,-36,336)])+[disk(*TEMP,4.),disk(*GUARD_TURN,6.8)]+[disk(x,float(np.interp(x,*zip(*WALL))),3.4) for x in WALL_PEGS]+[disk(*KT,BK+.6),disk(*AT,BA+.6),disk(0,500,27),disk(0,92,19.5)]+[disk(*q,4.2) for q in c]+[disk(*q,5.) for q in A4]+[disk(*q,5.8) for q in M5]+[SFR.BAR.buffer(2.5),PAD.buffer(1.),PADR.buffer(1.),SHOE.buffer(1.)]+[disk(*q,3.2) for q in AD_]
    if left: keep.append(SLOT.buffer(3)); keep+=[disk(*q,3.) for q in LEVER+[TCAB]]
    keep+=[rect(x-3.2,z,8.4,4.6,1.) for x,y,z in EDGE if (y>0)==bool(left)]
    keep+=[rect(-15,z,120,2) for z in(127,143,186,206,226,243,294,322,374.5,427,440,462)]+[rect(-10,z,90,2,0,a) for a,z in((52,131),(-52,131),(48,164),(-48,164),(52,216),(-52,216),(45,447),(-45,447))]
    r=[]
    for q in polys(f.difference(uni(keep))):
        for rr in(3,2,1.2):
            t=q.buffer(-rr)
            if not t.is_empty and t.buffer(rr).area>.80*q.area: r+=[i for i in polys(t.buffer(rr,24)) if i.area>22]; break
    return uni([p for p in polys(uni(r).buffer(-1.5).buffer(1.5,24)) if p.area>25])
floor=[(3.5+.8*(1-cos(a)),.8*(1-sin(a))) for a in(0,.4,.8,1.2,pi/2)]
FLAT5=[(0,3),(4.4,3),(4.4,-.3),(2.65,-2.05),(2.65,-19),(0,-19)]
FLAT4=[(0,3),(3.65,3),(3.65,-.3),(2.15,-1.8),(2.15,-9),(0,-9)]
def letters(left):
    """part number, side and metal, read from below upwards, in flat (x, z): the right frame is mirrored later, so its letters are turned over here"""
    from build123d import Text; q=[]; sd=1 if left else -1
    for t,size,x0,z0 in(("FR-100 "+("L" if left else "R"),4.2,1.,206.),("7075-T7351",2.4,7. if left else -4.6,206.)):
        for f in Text(t,size/.75,font_path=KIT.FONT).faces():
            o=[(v.X,v.Y) for v in [f.outer_wire()@(k/200) for k in range(200)]]; h=[[(v.X,v.Y) for v in [w@(k/60) for k in range(60)]] for w in f.inner_wires()]; g=lambda P:[(x0+sd*(b+(size/2)),z0+a) for a,b in P]; q.append(sg.Polygon(g(o),[g(i) for i in h]).buffer(0))
    return uni(q)
WY_=lambda di,x,z:L.width_at(x,z)-SFR.at(di,x,z)
WALLJ=lambda left:[(float(fx(z,-1))-5.4,z,k%2) for k,z in enumerate(SFR.WJ) if SFR.ledge(left).buffer(-2.2).contains(sg.Point(fx(z,-1)-5.4,z))]      # joints of the rear wall: screw M3, dowel d 3 in turn
def flat_spot(left,w,h,taken):
    """a place on a pocket's floor for a line of letters w x h, upright (0) or lying (90); taken: boxes in use"""
    best=None
    for q in polys(pockets(left).buffer(-1.6)):
        for a,(u,v) in((0,(w,h)),(90,(h,w))):
            x0,z0,x1,z1=q.bounds
            for x in np.arange(x0+u/2,x1-u/2+.1,1.):
                for z in np.arange(z0+v/2,z1-v/2+.1,1.):
                    b=sg.box(x-u/2,z-v/2,x+u/2,z+v/2)
                    if q.contains(b) and not any(b.intersects(t) for t in taken): m=q.exterior.distance(b); best=max(best or (-1,),(m,x,z,a)) 
    if best is None: raise SystemExit(f"no place for letters {w} x {h}")
    taken.append(sg.box(best[1]-(w if best[3]==0 else h)/2,best[2]-(h if best[3]==0 else w)/2,best[1]+(w if best[3]==0 else h)/2,best[2]+(h if best[3]==0 else w)/2).buffer(1.)); return best[1:]
def frame(left):
    face=PF.difference(win).difference(SFR.BAR); face=face.difference(SLOT) if left else face; sd=1 if left else -1; FIX=[q for q in LUGS if not on_wall(*q,left)]
    lug=[]
    for x,z,d in FIX: a=x_at(z,d,6.9); q=rect((a+x-d*11)/2,z,abs(a-x)+11,8.4,1.6); lug.append(q)
    led=SFR.ledge(left); whole=uni([PF,uni(lug),led]).buffer(1.5,24).buffer(-3.,24).buffer(1.5,24); di=SFR.inner(left,PF,pockets(left)); tick("map")
    s=prism(face,[(0,.6),(.6,0),(24,0)])^SFR.solid(di,face)
    s=s-prism(letters(left),[(-1,0),(.18,0)])-prism(uni([q.buffer(.2,24) for q in polys(WIN)]),[(-1,-1.6),(0,-.6),(.8,.2),(.9,.2)])
    s=s+prism(whole.intersection(uni(lug).buffer(2.6)).difference(led.buffer(.5)),[(1.9,.3),(2.2,0),(DEEP-.2,0),(DEEP,.2)])+prism(led,[(4.45,0),(6.2,0),(6.4,.2)])+prism(rnd(FOOTW,.8,.8),[(3.,.3),(3.3,0),(9.1,0),(9.5,.4)])+(prism(sg.box(25.,463.,27.9,483.),[(3.,0),(12.,0)])^SFR.solid(np.where(SFR.XX>26.,SFR.D(SFR.WY-SFR.foot(SFR.XX,SFR.ZZ)),6.4),sg.box(-80,60,60,540)))
    cut=[prism(SFR.POCKET,SFR.FLOOR)]+[prism(disk(x,z,r),[(-1,-2.2),(1.2,0),(2,0)]) for x,z,r in((0,500,22.7),(0,92,13.6))]+[prism(disk(x,z,r),[(-1,-1.45),(.45,0),(2,0)]) for x,z,r in((*KT,11.1),(*AT,8.1))]      # seat rings of the two joints are 1.2 wide and stay bright
    taken=[]; 
    for t,h in((("PL2-0001",3) if not left else ("02",3)),("7075-"+("L" if left else "R"),3),("DRAWN, NOT BUILT",2.2)): q=textpoly(t,h,0,0); b=q.bounds; x,z,a=flat_spot(left,b[2]-b[0]+.6,b[3]-b[1]+.6,taken); cut.append(prism(textpoly(t,h,x,z,a,not left),[(3.2,0),(5,0)],50))
    s=side(s-add(cut)); tick("bent "+("L" if left else "R"))
    s-=m3.Manifold.cube((40.,2*REARY,16.4)).translate((-63.5,-REARY,141.8))+m3.Manifold.cube((35.,2*19.7,17.5)).translate((-15.,-19.7,151.7))-m3.Manifold.cube((23.,99.,40.)).translate((-15.,-49.5,140.))+m3.Manifold.cube((23.,2*19.8,17.)).translate((-15.,-19.8,152.))+m3.Manifold.cube((33.6,2*15.2,13.1)).translate((-48.6,-15.2,161.5))      # the last: the ankle drive comes in past here, swung back by 14 degrees
    s=s+add([ycone([(0,34.3),(22.2,34.3),(22.6,34.7),(26,39.5),(26,42.4),(0,42.4)],0,500),ycone([(0,14.6),(11.5,14.6),(11.7,14.8),(11.7,15.5),(13.3,15.5),(13.6,15.8),(13.6,18.),(14.2,18.6),(16.2,18.6),(16.8,19.2),(18.2,24.),(18.2,26.5),(0,26.5)] if left else [(0,14.6),(11.5,14.6),(11.7,14.8),(11.7,20.8),(17.7,20.8),(18.,21.1),(18.2,24.),(18.2,26.5),(0,26.5)],0,92),ycone([(0,28.45),(13.6,28.45),(14.,28.85),(14.,43.),(0,43.)],*KT),ycone([(0,27.5),(10.6,27.5),(11.,27.9),(11.,32.5),(0,32.5)],*AT)])
    ys=34.6 if left else 35.      # the left bearing's outer ring has .4 of air on both sides, the right one is clamped
    cut=[ycone([(0,30),(17,30),(17,ys),(18.5,ys),(18.5,42.2),(18.8,42.5),(22.6,42.5),(22.6,43.2),(21.95,43.5),(21.95,44.9),(22.7,45.5),(22.7,60),(0,60)],0,500),ycone([(0,13),(10.8,13),(10.8,14.6),(10.5,14.9),(10.5,30.3),(10.8,30.6),(13.6,30.6),(13.6,60),(0,60)],0,92)]
    cut+=[ycone([(0,20),(9.75,20),(9.75,30.1),(11.,30.1),(11.,37.1),(11.1,37.3),(11.1,60),(0,60)],*KT),ycone([(0,20),(7.,20),(7.,28.2),(8.,28.2),(8.,33.2),(8.1,33.4),(8.1,60),(0,60)],*AT)]      # seats of the drives' ball rings, GE12C and GE8C, pressed in from outside against a shoulder
    cut+=[ycone([(0,20),(11.,20),(11.,27.5),(0,27.5)],*AT),ycone([(0,20),(14.,20),(14.,28.45),(0,28.45)],*KT)]      # the drives' thrust discs turn on these two faces
    cut+=[yc(1.25,38.,60,*LOCK[:2],32),ycone([(0,LOCK[2]-1.6),(1.5,LOCK[2]-1.6),(3.05,LOCK[2]),(3.05,60),(0,60)],*LOCK[:2])]
    cut+=[put(drill(1.12,8),on_skin(x,z,8)) for x,z,d in FIX]+[put(drill(.8,8),on_axis((x-3.6,abs(y),z),(1,0,0))) for x,y,z in EDGE if (y>0)==bool(left)]
    if not left: cut.append(ycone([(11.7,15),(17.7,15),(17.7,20.8),(11.7,20.8)],0,92))      # flat all round for the angle sensor's cup
    if not left: cut.append(m3.Manifold.cube((9.4,4.4,4.2)).translate((-4.7,33.2,474.2)))      # room for the plug of the knee's angle sensor
    if not left: cut+=[yc(.8,19,25.8,14.3*cos(radians(a)),92+14.3*sin(radians(a)),24) for a in(0,180,240)]+[yc(.8,33,38.,20.6*cos(radians(a)),500+20.6*sin(radians(a)),24) for a in(0,120,240)]      # the two angle sensors' cups
    cut+=[put(lathe(FLAT5,48),on_skin(x,z,0)) for x,z in M5+M5A]+[put(lathe(FLAT4,48),on_skin(x,z,1.15 if x<-20 else 0)) for x,z in A4]+[yc(1.5,L.width_at(x,z)-9,L.width_at(x,z)-2.4,x,z,40) for x,z in AD_]+[yc(2.5,L.width_at(x,z)-14,L.width_at(x,z)-4.,x,z,48) for x,z in DOA]
    cut+=[side(prism(WIN_.buffer(-.05).difference(win.buffer(-.4)).difference(sg.box(3.,230.,30.,300.)),[(-1,0),(2.6,0)]))]      # the windows' ribs stand back 2.6: the clear panes run over them in one piece, flush
    cut+=[put(drill(1.3,5.6),on_skin(x,z,5.6)) for x,z in GUARD_STUDS]+[put(lathe([(0,3),(2.75,3),(2.75,-.3),(1.4,-1.65),(1.4,-19),(0,-19)],40),on_skin(x,z,0)) for x,z in COLLAR_SCREWS+CAN(left)]+[put(drill(1.05,9),on_skin(*TEMP,11.5))]+[yc(1.05,L.width_at(x,q:=float(np.interp(x,*zip(*WALL))))-13,L.width_at(x,q)-3.6,x,q,28) for x in WALL_PEGS]
    cut+=[put(drill(2.6,24),on_skin(*GUARD_TURN,20)),put(m3.Manifold.cube((9.6,1.9,24.)).translate((-4.8,-.95,-20.)),on_skin(*GUARD_TURN,0))]      # the quarter turn's pin passes this slot and turns behind it
    zz=np.linspace(427.,461.,18); cut+=[side(prism(sg.Polygon([(fx(z,-1)-6.,z) for z in zz]+[(fx(z,-1)+5.4,z) for z in zz[::-1]]),[(-.4,-.4),(3.,4.8)]))]      # the fan's air turns round the frame's rear edge here: a ramp 5 wide and 3 deep instead of a corner
    if left: cut+=[yc(.8,30,L.width_at(x,z)-1.6,x,z,24) for x,z in LEVER]+[ycone([(0,25),(2.7,25),(2.7,35.9),(2.,36.6),(2.,44.),(2.2,44.2),(3.,44.2),(3.,60),(0,60)],*TCAB,40)]      # M2 for the lever's housing; the way of the thigh cable, 4 round, from the coil under the round cap to the inside
    if left: cut.append(m3.CrossSection([np.array([(-16.8,92.),(-18.4,93.6),(-18.4,90.4)])]).extrude(17.).transform(np.array([[1,0,0,0],[0,0,-1,31.5],[0,1,0,0]],float)))      # pointer for the angle marks on the ankle block
    if left: cut.append(put(drill(1.5,22),Pos(-9,46.5,441)*Rot(0,90,0)))
    cut+=[put(drill(1.5 if k else 1.25,9),on_skin(x,z,9)) for x,z,k in WALLJ(left)]
    if not left: y=L.width_at(*CAN_HOLE); cut+=[yc(1.025,20,float(WY_(di,*CAN_HOLE))+3.,*CAN_HOLE,28)]+[yc(.8,20,41.4,-41.9,z,24) for z in(326.6,333.)]+[put(drill(.8,4.),on_axis((-34.,y_,197.8),(-1,0,0))) for y_ in(19.,22.8)]      # the capacitor's clip; the lands of the two ribbons
    s=s-add(cut); s=add(sorted(s.decompose(),key=lambda q:-q.volume())[0]); holes=add([put(drill(1.7,7.6),clip_loc(q,-2.)) for q in CLIP if q[0]==sd]); return s-(holes if left else flip(holes))
def bare(V,N,F):
    """1 where the metal is cut after anodising: the two seat rings, the engraving, and every bore a bearing or bush sits in"""
    c=V[F].mean(1); n=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); n/=np.maximum(np.linalg.norm(n,axis=1),1e-9)[:,None]; x,y,z=c[:,0],np.abs(c[:,1]),c[:,2]; s=np.sign(c[:,1]); e=.3
    q=np.c_[-(Wv(x+e,z)-Wv(x-e,z))/2/e,np.ones(len(x)),-(Wv(x,z+e)-Wv(x,z-e))/2/e]; q/=np.linalg.norm(q,axis=1)[:,None]; d=(Wv(x,z)-y)*q[:,1]; q[:,1]*=s; k=np.einsum("ij,ij->i",n,q); from_edge=np.array([0.]); w=np.zeros(len(F),int)
    P2=[sg.Point(a,b) for a,b in zip(x,z)]; import shapely as sh_; near=sh_.distance(PF.boundary,np.array(P2)); inn=sh_.distance(WIN.boundary,np.array(P2)); rk=np.hypot(x,z-500); ra=np.hypot(x,z-92)
    w[(d<1.4)&(k>.45)&(k<.9)&((abs(rk-23.3)<1.3)|(abs(ra-14.4)<1.2))]=1
    w[(d>.08)&(d<.4)&(k>.9)&(np.abs(x-2.)<12)&(abs(z-206)<22)]=1; w[(abs(n[:,1])<.05)&((rk<18.9)|(ra<10.7)|(np.hypot(x-KT[0],z-KT[1])<8.2)|(np.hypot(x-AT[0],z-AT[1])<6.1))]=1; return w
MT=["al_titan","al_milled"]; addm("frame_left","Side frame, left","al_titan",frame(1),mats=MT,which=bare); addm("frame_right","Side frame, right","al_titan",flip(frame(0)),mats=MT,which=bare); tick("frames")
def flat(d,l):
    """countersunk screw as kit.screw draws it, but with crests 0.45 of the pitch wide, so that the test of the way in can tell thread from shank"""
    D,H,x=KIT.HEAD[d]; r=d/2; q={3:.5,4:.7,5:.8}[d]; e=(D-d)/2+.1; p=[(0,0),(D*.5,0),(D*.5,-.15*d**.5),(r,-e),(r,-e-1)]; z=-e-1
    while z-q>-l+.2: p+=[(r-.55*q,z-q*.25),(r-.55*q,z-q*.3),(r,z-q*.55),(r,z-q)]; z-=q
    return turned(p+[(r-.35*q,-l),(0,-l)])-Pos(0,0,-H*.45)*extrude(RegularPolygon(x*.8/sqrt(3),6),H)
# ================================================================ bearing caps, trunnion caps: outer faces on the outline
def low(x,z,r=1.95): return min(L.width_at(x+r*cos(a),z+r*sin(a)) for a in np.arange(0,6.3,.5))-.08    # y of a flush head whose edge just stays under the skin
def cap(c,r,bore,y0,yh,pts,rs,rh,back=None):
    s=side(prism(disk(*c,r).difference(disk(*c,bore)) if bore else disk(*c,r),[(.12,.45),(.57,0),(14,0)],1.6),1.6)-yc(r+3,0,y0,*c)
    return s-add([yc(rs,0,60,*q,28) for q in pts]+[yc(rh,yh,60,*q,36) if yh else ycone([(0,(h:=low(*q))-2),(1.1,h-2),(1.1,h-1.1),(2.0,h-.2),(2.0,60),(0,60)],*q,36) for q in pts]+(back or []))
def nut_face(r): return min(L.width_at(r*cos(a),500+r*sin(a)) for a in np.arange(0,6.3,.1))-.15      # highest round face that stays under the skin whichever way the nut ends up turned
def ring_nut(play):
    """ring nut M45 x 1 that holds the knee bearing: round face under the skin, four holes for a pin spanner, twelve notches for the lock screw"""
    R=np.array([13.62,15,16.5,18,19.5,21,21.9]); face=[(float(r),nut_face(r)) for r in R]; th=[]; y=43.35
    while y<44.6: th+=[(21.93,y),(21.95,y+.02),(22.45,y+.27),(22.45,y+.72),(21.95,y+.97),(21.93,y+.99)]; y+=1.
    p=[(18.62,42.7),(18.9,42.6),(21.6,42.6),(21.93,42.9)]+th+[(21.93,45.33),(21.7,45.36)]+[(22.45,nut_face(22.45)-.35),(22.1,nut_face(22.1)-.02)]+face[::-1]+[(13.62,44.6+play/2),(16.6,44.6+play/2),(16.6,44.23+play),(18.62,44.23+play)]
    m=ycone(p,0,500); return m-add([yc(1.3,43.6,60,20.3*cos(radians(a)),500+20.3*sin(radians(a)),28) for a in(45,135,225,315)]+[yc(3.05,40,60,24.65*cos(radians(262+30*k)),500+24.65*sin(radians(262+30*k)),40) for k in range(12)])
addm("knee_cap_left","Ring nut M45 x 1 of the knee bearing, left","al_black",ring_nut(.17)); addm("knee_cap_right","Ring nut M45 x 1 of the knee bearing, right","al_black",flip(ring_nut(0.)))      # left: .4 of air to the bearing's ring, which slides in its bore
def plug(c,r,y0,g,back):
    """a cover that stays by its O-ring: groove from y g to g+1.1, floor 0.9 under the bore; half-round notch in the lower edge to lift it out with a thumbnail"""
    s=side(prism(disk(*c,r),[(.12,.45),(.57,0),(14,0)],1.6),1.6)-yc(r+3,0,y0,*c); w=L.width_at(c[0],c[1]-r); return s-(ycone([(0,g),(r+1,g),(r+1,g+1.1),(0,g+1.1)],*c)-yc(r-.8,0,60,*c))-yc(.9,w-1.,60,c[0],c[1]-r-.1,24)-back
def pin_cap(c,r,y0,g,hole,out):
    """a cover over a drive's pin: a sleeve that ends .05 from the pressed ball ring, so that the ring cannot walk out; held by its O-ring; stands `out` proud where the pin comes close to the skin"""
    s=side(prism(disk(*c,r),[(.12-out,.45),(.57-out,0),(18,0)],1.6),1.6)-yc(r+3,0,y0,*c); w=min(L.width_at(c[0]+r*cos(a),c[1]+r*sin(a)) for a in np.arange(0,6.3,.2)); low=L.width_at(c[0],c[1]-r)
    return s-(ycone([(0,g),(r+1,g),(r+1,g+1.1),(0,g+1.1)],*c)-yc(r-.8,0,60,*c))-(yc(.9,low-1.,60,c[0],c[1]-r-.1,24) if not out else m3.Manifold())-hole
pair("knee_trunnion_cap","Cover of the knee drive's pin, holds its ball ring, held by its O-ring","al_black",pin_cap(KT,11.,37.15,43.2,yc(8.9,30,42.,*KT),0.)); pair("ankle_trunnion_cap","Cover of the ankle drive's pin, holds its ball ring, held by its O-ring","al_black",pin_cap(AT,8.,33.25,33.55,yc(6.3,30,34.9,*AT)+yc(5.4,30,35.05,*AT),1.))
for nm,c,r_,g in(("knee",KT,11.,43.2),("ankle",AT,8.,33.55)): K.add(f"{nm}_trunnion_oring",f"O-ring {2*r_-1.6:.1f} x 1, cover of the {nm} drive's pin","rubber",turned([(r_-.79,.25),(r_-.6,.05),(r_-.1,.05),(r_+.09,.25),(r_+.09,.85),(r_-.1,1.05),(r_-.6,1.05),(r_-.79,.85)]),at_y([(c[0],g,c[1])]))
K.add("lock_screw_m3","Flush lock screw M3 x 7 at the ring nut's rim","steel_black",flat(3,7),at_y([(LOCK[0],LOCK[2]-.05,LOCK[1])]))
def lip(ro,ri,w): return turned([(ro,0),(ro,w),(ro-.7,w),(ro-.7,.7),(ri+.5,.6),(ri,.25),(ri+.1,0)])
K.add("knee_seal","Lip seal, knee bearing","rubber",lip(13.6,10.05,1.6),at_y([(0,44.9,500)])); K.add("knee_seal_edge","Seal shell, knee bearing","steel",tube(12.85,12.3,.7),at_y([(0,45.65,500)]))
K.add("knee_shim","Shim on the knee bearing, 0.2","steel",tube(18.3,16.8,.2),at_y([(0,44.02,500)],(-1,)))
K.add("clip_insert","Thread insert M2.5, cable clip","steel",tube(1.68,1.12,5.4),[clip_loc(q,0.) for q in CLIP])
SK=(1,-1); ONS=lambda q:[on_skin(x,z,1.3 if x<-20 else .15,s) for s in SK for x,z in q]; ON=lambda q,o:[on_skin(x,z,o,s) for s in SK for x,z in q]
K.add("member_screw_m4","Flush screw M4 x 12, into the feet of shelf and middle member","steel_black",flat(4,12),ONS([q for q in A4 if q not in M4["bridge_rear"]+M4A])); K.add("arch_screw_m4","Flush screw M4 x 14, into the feet of the knee arch","steel_black",flat(4,14),ON(M4A,.15)); K.add("arch_screw_m5","Flush screw M5 x 14, into the feet of the knee arch","steel_black",flat(5,14),ON(M5A,.15)); K.add("arch_dowel","Dowel pin d 5 x 10, frame to the knee arch","steel_ground",pin(5,10),[yax(x,s_*(L.width_at(x,z)-14.),z,s_) for s_ in SK for x,z in DOA]); K.add("member_screw_m4_rear","Flush screw M4 x 14, into the rear bridge","steel_black",flat(4,14),ONS(M4["bridge_rear"])); K.add("bridge_screw_m5","Flush screw M5 x 18, frame to the ankle's stop bridge","steel_black",flat(5,18),ON(M5,.15)); K.add("member_dowel","Dowel pin d 3 x 8","steel_ground",pin(3,8),[yax(x,s_*(L.width_at(x,z)-10.6),z,s_) for s_ in SK for x,z in AD_]); tick("small parts")
# ================================================================ cross members: arches, rings, shelf
P_=2/L.P
def secpoly(z,off,n=240): c,a,b=L.env(z); a-=off; b-=off; f=lambda v:copysign(abs(v)**P_,v); return sg.Polygon([(c+a*f(cos(2*pi*i/n)),b*f(sin(2*pi*i/n))) for i in range(n)])
def flange(x0,x1,z0,z1,t,r=2.5): m=side(prism(rect((x0+x1)/2,(z0+z1)/2,x1-x0,z1-z0,r),[(7.55,0),(6.55+t-.4,0),(6.55+t,.4)],1.6),1.8); return [m,flip(m)]
def bosses(nm,l=6.6,ro=4.2):
    """whole metal round a screw that would else end in a thin flange: ro - 2.0 = 2.2 of wall round an M4, 6.6 long, on the screw's own slanting axis"""
    return [put(lathe([(0,-8.),(ro,-8.),(ro,-6.5-l+.4),(ro-.4,-6.5-l),(0,-6.5-l)],48),on_skin(x,z,0,s)) for s in SK for x,z in M4[nm]]
def taps(nm): dw=[yc(1.5,L.width_at(x,z)-11,L.width_at(x,z)-5,x,z,40) for x,z in DOW.get(nm,[])]; return [put(drill(1.7,13),on_skin(x,z,19,s)) for s in SK for x,z in M4.get(nm,[])]+dw+[flip(q) for q in dw]
class Bow:
    """a band that lies along the front (+1) or back (-1) of the outline; flat coordinates u (along it), z, depth. It dives from 2.6 to 6.55 deep to pass under the cover lugs and the frames"""
    def __init__(s,zc,front):
        s.f=front; s.c,s.a,s.b=L.env(zc); s.T=np.linspace(-pi/2*.999,pi/2*.999,4001); X,Y=s.a*np.abs(np.cos(s.T))**P_,s.b*np.sign(s.T)*np.abs(np.sin(s.T))**P_; s.U=np.r_[0,np.cumsum(np.hypot(np.diff(X),np.diff(Y)))]; s.U-=s.U[2000]; s.ue=s.at_x(s.c+front*L.FR*s.a)
    def at_x(s,x): return float(np.interp(acos((abs(x-s.c)/s.a)**(1/P_)),s.T,s.U))
    def bend(s,m,fine=1.8):
        def w(q):
            u=q[:,0]; z=q[:,1]; k=np.clip((np.abs(u)-(s.ue-15))/6,0,1); d=q[:,2]+2.6+3.95*k*k*(3-2*k); t=np.interp(u,s.U,s.T); c,a,b=envv(z); return np.c_[c+s.f*(a-d)*np.abs(np.cos(t))**P_,-s.f*(b-d)*np.sign(t)*np.abs(np.sin(t))**P_,z]
        return m.refine_to_length(fine).warp_batch(w)
def arch(nm,z0,z1,x1,f0,f1,front,t,groove,rib=13.,solid_at=()):
    b=Bow((z0+z1)/2,front); zc=(z0+z1)/2; U=b.at_x(x1); lo=b.ue-2.5; p=rnd(uni([rect(0,zc,2*U,z1-z0)]+[rect(s*(U+lo)/2,(f0+f1)/2,U-lo,f1-f0) for s in SK]),2.2,5)
    m=prism(p,[(0,.45),(.45,0),(t-.45,0),(t,.45)],1.8); n=int((2*b.ue-9)/rib); w=(2*b.ue-9)/n
    ctr=[-b.ue+4.5+w*(i+.5) for i in range(n)]; ctr=[u for u in ctr if all(abs(abs(u)-q)>w/2+2.6 for q in solid_at)]; g=[rect(u,zc,w-1.8,z1-z0-3.6,1.7) for u in ctr]; m-=prism(uni(g),[(-1,-1.3),(.3,0),(groove-.6,0),(groove-.2,.2),(groove,.6)],1.8)
    m-=prism(uni([disk(u,zc,min(1.6,(z1-z0-3.6)/2-.5)) for u in ctr]),[(groove-1,0),(t+1,0)])
    return b.bend(m)-add(taps(nm)),b
def plate(z,z0,z1,cut,o=2.6,only=None):
    c,a,_=L.env(z); e=L.FR*a+1.1; p=uni([secpoly(z,o).difference(sg.box(c-e,-99,c+e,99)),secpoly(z,7.6)]); p=p.intersection(only) if only else p; p=rnd(p.difference(cut),1.2,1.2); return prism(p,[(z0,.35),(z0+.35,0),(z1-.35,0),(z1,.35)])
def cells(z,off,x0,cuts,r=3.): f=secpoly(z,off).intersection(sg.box(x0,-99,99,99)).difference(uni(cuts)); return uni([rnd(q,r,0) for q in polys(f) if q.area>40 and not q.buffer(-r).is_empty])
kx=lambda z:KT[0]+L.K_DIR[0]*(z-KT[1])/L.K_DIR[1]; ax=lambda z:AT[0]+L.A_DIR[0]*(z-AT[1])/L.A_DIR[1]
def way(x,r,sw): return sg.LineString([(x,0),(x+sw,0)]).buffer(r,64)
def up(p,z0,z1,c=0.): return prism(p,[(z0,0),(z1,0)] if not c else [(z0,c),(z0+c,0),(z1-c,0),(z1,c)])
def swept(r,zc,h=60.):
    """the knee drive's housing, radius r, between 0 and 7 degrees back (it swings 6.1; forward it moves away) about its trunnion, cut at height zc as a flat shape in x, y"""
    o=[]
    for g in range(0,8): a=atan2(L.K_DIR[0],L.K_DIR[1])-radians(g); o.append(disk(KT[0]+tan(a)*(zc-KT[1]),0,r))
    return uni(o)
def ring_mid():
    """one piece in front of the knee drive: carries the battery's foot, ties the frames in the middle"""
    lo=max(-99,0); hole=uni([swept(28.2,z) for z in(275,281,287,294)]+[sg.box(-40,-32.5,4.6,-17)])
    trunk=uni([rect(2.4,d*41,9.6,15.4,3.6) for d in SK]); feet=9.
    c=[rnd(q,2.5,0) for q in polys(secpoly(284,9.5).intersection(sg.box(10.4,-99,99,99)).difference(uni([bar((8,0),(60,13),2.6),bar((8,0),(60,-13),2.6)]+[rect(12,d*28.4,30,8.6) for d in SK]))) if q.area>40]
    sh=secpoly(284,2.6).difference(sg.box(-99,-99,fx(284,1)+1.1,99)).union(secpoly(284,7.6).intersection(sg.box(-14,-99,99,99))).difference(uni([hole,trunk,uni(c)]))
    sh=sh.intersection(uni([sg.box(3.9,-99,99,99)])); sh=max(polys(rnd(sh,1.,1.)),key=lambda q:q.area)
    web=secpoly(281,8).intersection(sg.box(4.,-31,8.,31)).difference(hole)
    web=add(up(rnd(web,.8),276.5,283,.3),m3.Manifold.cube((3.6,63.,5.2)).translate((7.4,-31.5,277.5))-(m3.Manifold.cube((2.1,70.,2.1)).translate((9.,-35.,277.4))-m3.Manifold.cylinder(70.,2.,2.,48,True).rotate((90,0,0)).translate((9.,0.,279.5))))      # deeper towards the front: the ring's most bent place; its lower front edge is round for the air
    s=add(prism(sh,[(282.2,.3),(282.5,0),(285.5,0),(285.8,.3)]),web,flange(7.5,14.6,282.4,293.4,3.4),bosses("ring_mid"))
    groove=uni([rect(24,d*28.4,60,4.2) for d in SK]); return s-add([up(groove,283.2,300),up(rect(24,0,60,62.6),285.8,300)] + [up(disk(h["at"][0],h["at"][1],.8 if "thread" in h else 1.05),282.6 if "thread" in h else 283.7,290) for h in PACK]+taps("ring_mid"))
def shelf_top():
    """over the battery: its top rails run under two lands, its latches catch behind two keepers"""
    only=sg.box(2.5,-99,60,99); t=uni([rect(3,d*43.5,19.2,19,4) for d in SK]); c=cells(437.6,9,6,[bar((0,7),(60,17),2.4),bar((0,-7),(60,-17),2.4)]).difference(secpoly(437.6,7.).difference(secpoly(437.6,10.6)).intersection(sg.box(8,-99,26,99)))      # a rim 3 wide joins the plate to its two feet
    keep=[up(rect(24.4,d*32.9,5.2,4.2,.8).intersection(secpoly(431,3.2)),431.2,434.8,.3) for d in SK]; land=[up(rect(10.5,d*28.4,15,4,.8),433.85,434.6,.2) for d in SK]
    return add(plate(437.6,434.2,437.6,uni([t,c]),only=only),flange(12.2,20.2,422.6,437.4,3.4),bosses("shelf_top"),keep,land)-add(taps("shelf_top"))
br,_=arch("bridge_rear",146.,154.2,-31.5+4.6,142.,158.,-1,3.7,1.8); FY=REARY-.08                                          # flat feet, .08 free a side: slides in from behind between the closed frames; its four screws draw the gap shut
br-=add([m3.Manifold.cube((60.,40.,40.)).translate((-39.2,s_*(FY+20)-20,130.)) for s_ in SK])+m3.Manifold.cube((60.,80.,40.)).translate((-24.5,-40.,130.))
foot_=prism(sg.Polygon([(-40.8,16.6),(-39.8,15.6),(-25.1,15.6),(-24.5,16.2),(-24.5,FY-1.),(-26.2,FY),(-39.2,FY),(-40.8,FY-1.2)]),[(142.,.4),(142.4,0),(157.6,0),(158.,.4)]); foot_=foot_.transform(np.array([[1,0,0,0],[0,1,0,0],[0,0,1,0]],float))
br=br+foot_+foot_.mirror((0,1,0))-add(taps("bridge_rear")); addm("bridge_rear","Rear bridge","al_black",sorted(br.decompose(),key=lambda q:-q.volume())[0])
# ================================================================ the rear wall, and the shoe of the ankle's cross bar
def ring_(z,o,n=240): c,a,b=L.env(z); T=2*pi*np.arange(n)/n; return np.c_[c+(a-o)*np.sign(np.cos(T))*np.abs(np.cos(T))**P_,(b-o)*np.sign(np.sin(T))*np.abs(np.sin(T))**P_]
def loft(R):
    """flat outlines one over the other, [(z, points)], as one solid"""
    n=len(R[0][1]); m=len(R); V=np.concatenate([np.c_[p,np.full(n,z)] for z,p in R]+[np.array([[*R[0][1].mean(0),R[0][0]],[*R[-1][1].mean(0),R[-1][0]]])]); a=np.arange(n); b=(a+1)%n; F=[]
    for i in range(m-1): o=i*n; F+=[np.c_[o+a,o+b,o+n+b],np.c_[o+a,o+n+b,o+n+a]]
    e=(m-1)*n; return solid(V,np.concatenate(F+[np.c_[b,a,np.full(n,m*n)],np.c_[e+a,e+b,np.full(n,m*n+1)]]))
def shell_(d0,d1,dx,z0,z1):
    """layer between depths d0 and d1 round the back, behind the frames' rear edge moved by dx, z0 to z1"""
    z=np.arange(z0,z1+.1,2.); y=np.arange(z0-2,z1+2.1,2.); cut_=lambda q:loft([(v,np.array([(-150.,-99.),(fx(v,-1)+dx,-99.),(fx(v,-1)+dx,99.),(-150.,99.)])) for v in q]); return ((loft([(v,ring_(v,d0)) for v in z])-loft([(v,ring_(v,d1)) for v in y]))^cut_(y)).simplify(.004)
def rear_wall():
    """2 mm aluminium round the back from z 162 to 410: closes the box between the side frames. Its flange lies from behind on the frames' ledges, screw and dowel in turn; behind it the wall steps in and leaves 3 mm for the cooling air under the calf shell"""
    a,b=162.,410.; w=add(shell_(2.4,4.4,-.8,a,b)-shell_(2.,5.,-12.5,a-2,b+2),shell_(2.4,6.,-10.5,a,b)-shell_(2.,7.,-12.5,a-2,b+2),shell_(4.,6.,-10.5,a,b)); cut=[]
    dent=lambda i:m3.Manifold.cube((40.,27.3-2*i,32.-2*i)).translate((-90.,-13.3+i,252.+i)); w=(w-dent(0.))+(shell_(2.1,3.3,-10.5,248,288)^dent(0.))+((shell_(2.1,6.,-10.5,248,288)^dent(0.))-dent(1.3))      # a dent 2.7 deep, 1.2 thick: the knee motor, its brake's stop, pin and spring come through here when the knee is bent beyond 100 degrees
    for z in(180.,212.,244.):
        for s_ in SK:
            x=fx(z,-1)-15.; n=np.array(normal(x,z)); n[1]*=s_; X_=np.cross([0,0,1.],n); X_/=np.linalg.norm(X_); cut.append(m3.Manifold.batch_hull([m3.Manifold.cylinder(18.,3.,3.,32,True).translate((0,d,0)) for d in(-10.,10.)]).transform(np.c_[X_,np.cross(n,X_),n,[x,s_*L.width_at(x,z),z]]))      # six slots: the ducts' air back in to the ankle motor
    cut.append(m3.Manifold.cube((40.,60.,40.)).translate((-77.,12.,264.)))                                                              # the brake's release cable, left
    for y_,z,d in((0.,318.9,(-1,0,0)),(-14.7,219.5,(-1,-tan(radians(22)),tan(radians(13))))): cut.append(put(m3.Manifold.cylinder(30.,2.5,2.5,32,True),on_axis((-52.,y_,z),d,(0,1,0))))      # a grease needle's way to each ball screw
    cut.append(shell_(3.2,9.,-.4,197.,205.)^m3.Manifold.cube((10.8,30.,8.5)).translate((-50.8,-35.,196.8)))      # the ankle ribbon's block stands here, right
    for left,s_ in((1,1),(0,-1)):
        cut+=[put(drill(1.5,12),on_skin(x,z,9,s_)) if k else put(lathe([(0,3),(3.05,3),(3.05,-2.45),(1.6,-3.9),(1.6,-9),(0,-9)],36),on_skin(x,z,0,s_)) for x,z,k in WALLJ(left)]
        for x,z,d in LUGS:
            if on_wall(x,z,d,left): w=w+(put(drill(3.4,3.),on_skin(x,z,4.4,s_))^shell_(1.9,4.4,-.8,z-6,z+6)); cut.append(put(drill(1.12,3.2),on_skin(x,z,4.3,s_)))      # a pad under each screw of the calf shell
    return max((w-add(cut)).decompose(),key=lambda q:q.volume())
addm("rear_wall","Rear wall between the side frames","al_milled",rear_wall()); tick("rear wall")
K.add("wall_screw","Flush screw M3 x 5, rear wall to the frames","steel_black",flat(3,5),[on_skin(x,z,2.45,s_) for left,s_ in((1,1),(0,-1)) for x,z,k in WALLJ(left) if not k])
K.add("wall_dowel","Dowel pin d 3 x 4.4, rear wall to the frames","steel_ground",pin(3,4.4),[on_skin(x,z,6.4,s_) for left,s_ in((1,1),(0,-1)) for x,z,k in WALLJ(left) if k])
def shoe(left,out):
    """steel under which the ankle's cross bar presses upwards at a dead motor: half from inside, half from outside, each with a lip on the wall's face; bonded"""
    di=SFR.inner(left,PF,pockets(left)); m_=SFR.at(di,2.5,182.)/2; seat=SFR.BAR.buffer(-.05).difference(SFR.BARTOP).intersection(sg.box(-4.65,177.,9.65,190.)); seat=max(polys(seat),key=lambda q:q.area); lipp=sg.box(-3.5,179.1,8.5,183.5).buffer(-1.).buffer(1.,16); lipp=lipp.difference(sg.box(-3.5,170.,8.5,179.07))
    if out: q=prism(seat,[(-.65,0),(m_-.1,0)])+prism(lipp,[(-.65,.2),(-.45,0),(-.05,0)])
    else: q=(prism(seat,[(m_+.1,0),(24,0)])^SFR.solid(di+1.05,sg.box(-80,60,60,540)))+((prism(lipp,[(2.,0),(24,0)])^SFR.solid(di+1.05,sg.box(-80,60,60,540)))-SFR.solid(di+.05,sg.box(-80,60,60,540)))
    return side(q,1.5)
for n_,left in(("left",1),("right",0)):
    for w_,out in(("inside",0),("outside",1)): q=shoe(left,out); addm(f"bar_shoe_{w_}_{n_}",f"Steel shoe over the ankle's cross bar, {n_}, half from {w_}","steel_ground",q if left else flip(q))
tick("shoes")
addm("ring_mid","Middle cross member, carries the battery's foot","al_black",ring_mid()); addm("shelf_top","Shelf over the battery","al_black",shelf_top()); tick("members")
tick("the rest")
K.done(); _f=os.path.join(OUT,"frame.npz"); _z=dict(np.load(_f)); np.savez(_f,**_z,**EXTRA); tick("done")

import sizes; sizes.check("frame")
