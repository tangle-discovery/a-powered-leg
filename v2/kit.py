"""The builders' tool box. Every function returns a closed solid (build123d) made at the origin, axis along +Z unless said otherwise, mm.
    from kit import *            # brings in build123d, layout as L, and everything below
    K=Kit("knee")
    K.add("shaft","Knee shaft","steel_ground",solid,group="thigh")                       one piece, already in leg coordinates
    K.add("cap_screw_m4","Cap screw M4 x 12","steel_black",screw(4,12),at=[Pos(..),..],group="shank")   one shape, many pieces: ALWAYS do repeats like this
    K.done()                     # meshes, writes ~/v2/out/knee.npz and v2/out/knee.json, prints pieces, kinds, what leaves the outline
Place things: Pos(x,y,z), Rot(rx,ry,rz) degrees, A*B; on_axis(p,d) puts +Z along direction d at point p; kdrive_at(s), adrive_at(s) sit on the drives at station s, +Z towards the eye."""
import sys,os
_h=os.path.dirname(os.path.abspath(__file__)); _p=sys.path[:]; sys.path[:]=[q for q in _p if os.path.abspath(q or ".")!=_h]
[os.environ.setdefault(k,"1") for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS")]      # one processor each: fourteen people share this box
import socket,logging.handlers      # Python's own, fetched before our v2/socket.py (the leg's socket) can stand in its way
sys.path[:]=_p
import os,sys,json,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, layout as L
from math import *
from build123d import *
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepTools import BRepTools
from OCP.BRep import BRep_Tool
from OCP.TopLoc import TopLoc_Location
from OCP.TopAbs import TopAbs_REVERSED
from OCP.StdPrs import StdPrs_ToolTriangulatedShape as ST
OUT=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); HERE=os.path.dirname(os.path.abspath(__file__))
MATS="al_milled al_black al_bead al_titan ti steel steel_ground steel_black brass bronze copper_wire copper_bar magnet laminations carbon carbon_satin carbon_edge glass pcb pcb_gold chip ceramic solder plastic_black plastic_white nylon rubber rubber_orange silicone silicone_dark foam fabric cell_wrap nickel kapton cable_white cable_black cable_red cable_blue cable_orange braid_steel braid_nylon heatshrink label spring_paint paint_titan paint_orange ptfe led grease".split()
def on_axis(p,d,x=(0,1,0)):
    """a place at point p with +Z along d and +X as near to x as it goes"""
    return Location(Plane(origin=p,z_dir=d,x_dir=np.cross(np.cross(d,x),d).tolist() if abs(np.dot(np.array(d)/np.linalg.norm(d),x))<.999 else (1,0,0)))
def kdrive_at(s,turn=0): return on_axis((L.K_TRUN[0]+L.K_DIR[0]*s,0,L.K_TRUN[1]+L.K_DIR[1]*s),(L.K_DIR[0],0,L.K_DIR[1]))*Rot(0,0,turn)
def adrive_at(s,turn=0): return on_axis((L.A_TRUN[0]+L.A_DIR[0]*s,0,L.A_TRUN[1]+L.A_DIR[1]*s),(L.A_DIR[0],0,L.A_DIR[1]))*Rot(0,0,turn)
def ring(n,r,z=0,start=0): return [Rot(0,0,start+360*i/n)*Pos(r,0,z) for i in range(n)]
def cyl(r,h,z=0): return Pos(0,0,z)*Cylinder(r,h,align=(Align.CENTER,Align.CENTER,Align.MIN))
def tube(ro,ri,h,z=0): return cyl(ro,h,z)-cyl(ri,h+2,z-1)
def box(x,y,z,r=0,at=(0,0,0)):
    """centred in x,y, standing on z=0; vertical edges rounded r"""
    b=extrude(RectangleRounded(x,y,min(r,min(x,y)/2-.01)) if r else Rectangle(x,y),z); return Pos(*at)*b
def soft(s,r,edges=None):
    """round edges by r; if the kernel refuses, smaller, then not at all. Never leave a machined part with knife edges"""
    for q in (r,r*.5,r*.25):
        try:
            t=fillet(edges if edges is not None else s.edges(),q)
            if t.is_valid: return t
        except Exception: pass
    return s
def chamf(s,r,edges=None):
    for q in (r,r*.5):
        try:
            t=chamfer(edges if edges is not None else s.edges(),q)
            if t.is_valid: return t
        except Exception: pass
    return s
def turned(pts):
    """a lathe part: closed profile [(r,z),...] turned about Z"""
    return revolve(Plane.XZ*make_face(Polyline(*[(r,z) for r,z in pts],close=True)),Axis.Z)
HEAD={1.6:(3.,1.6,1.5),2:(3.8,2,1.5),2.5:(4.5,2.5,2),3:(5.5,3,2.5),4:(7,4,3),5:(8.5,5,4),6:(10,6,5),8:(13,8,6)}   # ISO 4762: head d, head height, hex
def screw(d,l,kind="cap",thread=True):
    """head on top of z=0, shank down to -l. kind: cap, button, flat (flush: head BELOW z=0), set. Threads are drawn as ring grooves"""
    D,H,x=HEAD[d]; hexa=extrude(RegularPolygon(x/sqrt(3),6),H)
    if kind=="cap": h=chamf(cyl(D/2,H),.12*d**.5,cyl(D/2,H).edges().group_by(Axis.Z)[-1])-Pos(0,0,H*.45)*hexa
    elif kind=="button": h=turned([(0,0),(D*.475,0),(D*.475,H*.12),(D*.36,H*.42),(D*.18,H*.55),(0,H*.57)])-Pos(0,0,H*.16)*extrude(RegularPolygon(x*.8/sqrt(3),6),H)
    elif kind=="flat": h=turned([(0,0),(D*.5,0),(D*.5,-.15*d**.5),(d/2,-(D-d)/2-.1),(0,-(D-d)/2-.1)])-Pos(0,0,-.6*((D-d)/2+.1))*extrude(RegularPolygon(x*.8/sqrt(3),6),H)
    else: return chamf(cyl(d/2,l,-l),.1*d)-Pos(0,0,-l*.5)*extrude(RegularPolygon(x*.7/sqrt(3),6),l)
    r=d/2; q0=.05 if kind!="flat" else -.62*((D-d)/2+.1); p=[(0,q0)]; pitch={1.6:.35,2:.4,2.5:.45,3:.5,4:.7,5:.8,6:1,8:1.25}[d]; top=-max(l-2.5*d-4,l*.15) if thread else -l
    p+=[(r,q0),(r,top)]
    if thread:
        z=top
        while z-pitch>-l+.3: p+=[(r-.55*pitch,z-pitch*.5),(r,z-pitch)]; z-=pitch
        p+=[(r-.5*pitch,-l)]
    return h+turned(p+[(0,-l)])
def washer(d,spring=False):
    D,t={1.6:(4,.3),2:(5,.3),2.5:(6,.5),3:(7,.5),4:(9,.8),5:(10,1),6:(12,1.6),8:(16,1.6)}[d]; w=tube(D/2,d/2+.15,t); return w-Pos(D/4+d/4,0,0)*Rot(20,0,0)*Box(D/2,.35,4) if spring else w
def nut(d): s,h={2:(4,1.6),2.5:(5,2),3:(5.5,2.4),4:(7,3.2),5:(8,4.7),6:(10,5.2),8:(13,6.8)}[d]; n=extrude(RegularPolygon(s/sqrt(3),6),h); return (n&turned([(0,0),(s*.5,0),(s*.62,h*.18),(s*.62,h*.82),(s*.5,h),(0,h)]))-cyl(d/2-.1,h+2,-1)
def pin(d,l): return chamf(cyl(d/2,l),.08*d)
def circlip(d,t=1.): return (tube(d/2+.13*d**.5+.8,d/2,t)-Pos(d/2,0,t/2)*Box(d*.55,d*.22,t*3))+[Pos(d*.5*.93+.9,s*(d*.11+1.1),0)*tube(1.3,.55,t) for s in(-1,1)]
def oring(d,cs): return Torus(d/2,cs/2)
def bearing(od,id,w):
    """list of (name,material,solid,places): outer ring, inner ring, balls, cage, two shields. Axis Z, centred at z=0"""
    m=(od+id)/4; b=(od-id)*.30; n=max(7,int(2*pi*m/(b*1.35))); g=Torus(m,b*.52)
    o=tube(od/2,m+b*.30,w,-w/2)-g; i=tube(m-b*.30,id/2,w,-w/2)-g; sh=tube(m+b*.44,m-b*.24,.25)
    return [("outer","steel_ground",soft(o,.25,o.edges().filter_by(GeomType.CIRCLE).group_by(SortBy.RADIUS)[-1]),[Pos()]),("inner","steel_ground",i,[Pos()]),("ball","steel_ground",Sphere(b/2),ring(n,m)),("cage","brass",tube(m+b*.16,m-b*.16,b*.55,-b*.275)-[q*Sphere(b/2+.05) for q in ring(n,m)],[Pos()]),("shield","steel",sh,[Pos(0,0,w/2-.5),Pos(0,0,-w/2+.25)])]
def coil(r,wire,length,turns,ends=True):
    """compression spring standing on z=0, round wire of diameter `wire`, mean radius r"""
    h=Helix(pitch=(length-wire)/turns,height=length-wire,radius=r); s=sweep(Plane(origin=h@0,z_dir=h%0)*Circle(wire/2),h); return Pos(0,0,wire/2)*s
def ballscrew(d,lead,l):
    """ground screw with a real helical ball groove, standing on z=0"""
    h=Helix(pitch=lead,height=l-.5*lead,radius=d/2+.12*lead); g=sweep(Plane(origin=h@0,z_dir=h%0)*Circle(.30*lead),h); s=chamf(cyl(d/2,l),.5)-Pos(0,0,.25*lead)*g; return s if s.is_valid and s.volume>0 else cyl(d/2,l)
def cable(points,d,bend=6.):
    """round cable through points (leg coordinates), smooth; d outer diameter"""
    e=Spline(*[tuple(p) for p in points]) if len(points)>2 else Line(tuple(points[0]),tuple(points[1])); return sweep(Plane(origin=e@0,z_dir=e%0)*Circle(d/2),e)
def twist(points,d,n=2,turns=6):
    """n wires twisted round each other along points: returns the n solids"""
    c=Spline(*[tuple(p) for p in points]); N=turns*8+1; r=[]
    for k in range(n):
        q=[]
        for i in range(N):
            t=i/(N-1); f=Plane(origin=c@t,z_dir=c%t); a=2*pi*(turns*t+k/n); q.append(tuple(f.from_local_coords((d*.55/sin(pi/max(n,2))*cos(a)*.95,d*.55/sin(pi/max(n,2))*sin(a)*.95,0))))
        r.append(cable(q,d))
    return r
def section(z,off=0.,n=40):
    """the outline at height z, moved inwards by off, as a closed curve"""
    c,a,b=L.env(z); a-=off; b-=off; f=lambda t:(copysign(abs(cos(t))**(2/L.P),cos(t)),copysign(abs(sin(t))**(2/L.P),sin(t))); return Pos(0,0,z)*Face(Wire(Spline(*[(c+a*f(2*pi*i/n)[0],b*f(2*pi*i/n)[1]) for i in range(n)],periodic=True)))
def body(off,z0,z1,step=30.):
    """the whole leg's outline as a solid from z0 to z1, moved inwards by off. Shells: body(0,..)-body(1.8,..). Then cut with boxes"""
    m=max(1,round((z1-z0)/step)); return loft([section(z0+(z1-z0)*i/m,off) for i in range(m+1)])
FONT=sys.prefix+"/fonts/DejaVuSans.ttf"      # build123d's own default font fails here; capitals come out .75 of the nominal size, so engrave() asks for size/.75
def engrave(s,text,size,at,depth=.2):
    """cut text into s; `at` is a Location whose +Z points out of the surface"""
    try: t=s-at*Pos(0,0,-depth)*extrude(Text(text,size/.75,font_path=FONT),depth+1); return t if t.is_valid else s
    except Exception as e: print('ENGRAVING LOST:',text,e); return s
def mesh(shape,tol,ang):
    BRepTools.Clean_s(shape.wrapped); BRepMesh_IncrementalMesh(shape.wrapped,tol,False,ang,False); V=[];N=[];F=[];n=0
    for f in shape.faces():
        loc=TopLoc_Location(); t=BRep_Tool.Triangulation_s(f.wrapped,loc)
        if t is None: continue
        ST.ComputeNormals_s(f.wrapped,t); T=loc.Transformation(); rev=f.wrapped.Orientation()==TopAbs_REVERSED; k=t.NbNodes()
        for i in range(1,k+1): q=t.Node(i).Transformed(T); d=t.Normal(i).Transformed(T); V.append((q.X(),q.Y(),q.Z())); s=-1 if rev else 1; N.append((s*d.X(),s*d.Y(),s*d.Z()))
        for i in range(1,t.NbTriangles()+1): a,b,c=t.Triangle(i).Get(); F.append((n+a-1,n+c-1,n+b-1) if rev else (n+a-1,n+b-1,n+c-1))
        n+=k
    return np.array(V,"f4"),np.array(N,"f4"),np.array(F,"i4")
def mat34(loc): t=loc.wrapped.Transformation(); return [round(t.Value(i,j),6) for i in(1,2,3) for j in(1,2,3,4)]
_PL=[None,None]
def _place(take):
    """two CAD builds at a time on this box: Kit() waits for a place, done() gives it back; a build that crashed inside a server loses it after 4 minutes"""
    import slot,threading
    if _PL[0]: q=_PL[0]; _PL[0]=None; _PL[1].cancel(); q.__exit__(None,None,None)
    if take: q=slot.slot("geo"); q.__enter__(); _PL[0]=q; _PL[1]=threading.Timer(240,lambda:_PL[0] is q and _place(False)); _PL[1].daemon=True; _PL[1].start()
def _over(x,y,z): c,a,b=L.env(z); r=(abs((x-c)/a)**L.P+abs(y/b)**L.P)**(1/L.P); return (1-1/r)*hypot(x-c,y) if r>1 else 0.   # mm outside the outline
class Kit:
    def __init__(s,module): _place(True); assert module in L.MODULES; s.m=module; s.P={}; s.t=time.time(); s.bad=[]
    def add(s,id,name,mat,shape,at=None,group="shank",tol=None,why=""):
        """tol: chord error in mm; left out, it follows the size (0.02 for a small screw, 0.12 for a large shell)"""
        assert mat in MATS,mat; assert group in L.GROUPS,group; assert id not in s.P,"id used twice: "+id
        if isinstance(shape,(list,tuple,ShapeList)): shape=Compound(children=list(shape)) if len(shape)>1 else shape[0]
        at=[Location()] if at is None else ([at] if isinstance(at,Location) else list(at)); bb=shape.bounding_box(); size=bb.diagonal; V,N,F=mesh(shape,tol or min(.12,max(.02,size/900)),.22 if size>12 else .35)
        if not len(F): s.bad.append(id+": empty"); return
        s.P[id]=dict(id=id,name=name,mat=mat,group=group,why=why,T=[mat34(q) for q in at],solids=len(shape.solids()),vol_mm3=round(shape.volume,2)); s.P[id]["_"]=(V,N,F)
        if not shape.is_valid: s.bad.append(id+": not a valid solid")
    def bearing(s,id,name,od,idd,w,at,group):
        """adds all pieces of a ball bearing at every place in `at` (axis +Z)"""
        at=[at] if isinstance(at,Location) else at
        for n,m,sh,pl in bearing(od,idd,w): s.add(f"{id}_{n}",f"{name}: {n}",m,sh,[a*q for a in at for q in pl],group)
    def done(s):
        os.makedirs(OUT,exist_ok=True); A={}; out=[]; tri=0
        for i,p in s.P.items():
            V,N,F=p.pop("_"); A[i+":v"],A[i+":n"],A[i+":f"]=V,N,F; T=np.array(p["T"]).reshape(-1,3,4); tri+=len(F)*len(T)
            if s.m not in("socket","foot") and p["group"]!="thigh":
                W=np.concatenate([V[::max(1,len(V)//300)]@t[:,:3].T+t[:,3] for t in T]); w=[_over(*q) for q in W[::max(1,len(W)//1500)] if q[2]>62]; m=max(w,default=0)
                if m>.35: out.append(f"{i} {m:.1f}")
        np.savez(os.path.join(OUT,s.m+".npz.tmp.npz"),**A); os.replace(os.path.join(OUT,s.m+".npz.tmp.npz"),os.path.join(OUT,s.m+".npz")); json.dump(dict(module=s.m,parts=list(s.P.values())),open(os.path.join(HERE,"out",s.m+".json"),"w"),separators=(",",":"))
        _place(False)
        print(f"{s.m}: {sum(len(p['T']) for p in s.P.values())} pieces of {len(s.P)} kinds, {tri/1e6:.2f} M triangles placed, {time.time()-s.t:.0f} s"); print("leaves the outline (mm):",out or "nothing"); print("problems:",s.bad or "none")
