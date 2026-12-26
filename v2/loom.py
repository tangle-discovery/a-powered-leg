"""LOOM: every electric wire of the leg with what holds it and what it ends in, and the cable that lets go the knee's brake by hand. Owner: loom.
All sizes are assumed; nothing here has been built. Each end is read from the neighbour's own files (v2/ports-boards.json, v2/out/*.json), never copied.
Between the ends v2/loom_route.py finds the way round everything solid, from the hints given here; finished ways are kept in ~/v2/loom/ways and made again when a neighbour or a hint changes.
The rule for bends: a tied bundle never tighter than 3 times its own thickness; near a plug, where the wires run loose side by side, no wire tighter than 3 times the wire.
The committed drawing was moved clear of frame and covers afterwards by v2/loom_shift.py; this file by itself does not draw it again.
v2/loom_bend.py bends knee and ankle and shows that every cable has the length for it. v2/loom_reach.py: room to pull each plug."""
import hashlib,inspect,pickle,keep
from kit import *
import loom_route as W
K=Kit("loom"); PL={}; LIB={}; CD=os.path.expanduser("~/v2/loom/cache"); os.makedirs(CD,exist_ok=True)
A3=lambda *p:np.array(p,float); U=lambda v:np.asarray(v,float)/np.linalg.norm(v)
def put(id,*loc): PL.setdefault(id,[]).extend(loc)
def part(id,name,mat,fn,*a,group="shank",tol=None):
    """a small solid, made once and kept while nothing it is made from has changed (v2/keep.py)"""
    f=os.path.join(CD,keep.key(fn,*a,tol,files=[__file__]))              # this file's whole text too: a changed line anywhere here draws all small solids anew
    if keep.ON and os.path.exists(f): m=pickle.load(open(f,"rb"))
    else:
        s=fn(*a); s=(Compound(children=list(s)) if len(s)>1 else s[0]) if isinstance(s,(list,tuple,ShapeList)) else s; z=s.bounding_box().diagonal; m=(*mesh(s,tol or min(.12,max(.02,z/900)),.22 if z>12 else .35),len(s.solids()),round(s.volume,2),s.is_valid); pickle.dump(m,open(f,"wb"))
    LIB[id]=(name,mat,group,m)
    if not m[5]: K.bad.append(id+": not valid")
def raw(id,name,mat,V,N,F,vol,group="shank"): LIB[id]=(name,mat,group,(V.astype("f4"),N.astype("f4"),F.astype("i4"),1,round(float(vol),2),True)); put(id,Location())
# ================================================================ curves and wires
class Path:
    """smooth curve through points; optional directions at the ends; asked by fraction of its length"""
    def __init__(s,pts,t0=None,t1=None,k=1.):
        P=np.array([tuple(p) for p in pts],float); h=np.linalg.norm(np.diff(P,axis=0),axis=1); n=len(P); A=np.zeros((n,n)); B=np.zeros((n,3))
        for i in range(1,n-1): A[i,i-1],A[i,i],A[i,i+1]=h[i],2*(h[i-1]+h[i]),h[i-1]; B[i]=3*(h[i]*(P[i]-P[i-1])/h[i-1]+h[i-1]*(P[i+1]-P[i])/h[i])
        for i,j,t in((0,1,t0),(n-1,n-2,t1)):
            if t is None: A[i,i],A[i,j]=2,1; B[i]=3*(P[max(i,j)]-P[min(i,j)])/h[min(i,j)]
            else: A[i,i]=1; B[i]=U(t)*k
        M=np.linalg.solve(A,B); q=[]
        for i in range(n-1):
            m=max(6,int(h[i]/.4)); t=np.linspace(0,1,m,endpoint=False)[:,None]; q.append((2*t**3-3*t**2+1)*P[i]+(t**3-2*t**2+t)*h[i]*M[i]+(-2*t**3+3*t**2)*P[i+1]+(t**3-t**2)*h[i]*M[i+1])
        s.set(np.vstack(q+[P[-1:]]))
    def set(s,Q): s.Q=Q; s.s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))]; s.L=s.s[-1]; return s
    def p(s,t): return np.array([np.interp(np.asarray(t)*s.L,s.s,s.Q[:,i]) for i in range(3)]).T
    def d(s,t): e=min(.3/s.L,.02); return U(s.p(min(t+e,1))-s.p(max(t-e,0)))
    def at(s,t,turn=0,x=(1,0,0)): d=s.d(t); return on_axis(tuple(s.p(t)),tuple(d),x if abs(np.dot(d,U(x)))<.95 else (0,1,0))*Rot(0,0,turn)
    def part(s,a,b): t=np.linspace(a,b,max(3,int((b-a)*s.L/.5))); return Path.__new__(Path).set(s.p(t))
    def tz(s,z): return float(s.s[int(np.argmin(abs(s.Q[:,2]-z)))]/s.L)
    def rmin(s):
        q=s.p(np.linspace(0,1,max(8,int(s.L/1.5)))); a=np.diff(q,axis=0); l=np.linalg.norm(a,axis=1); c=np.clip((a[1:]*a[:-1]).sum(1)/(l[1:]*l[:-1]),-1,1); w=np.arccos(c)/((l[1:]+l[:-1])/2); return 1/max(w.max(),1e-6)
def tubemesh(e,d,di=0.,sides=None,flat=1.):
    """closed round wire (or a sleeve with bore di) along e"""
    n=sides or (9 if d<1.3 else 12 if d<2.3 else 16 if d<5 else 28); m=max(3,int(e.L/(max(.55,min(1.6,d*.4))))); P=e.p(np.linspace(0,1,m)); T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]
    x=np.cross(T[0],(0,0,1.) if abs(T[0][2])<.9 else (0,1.,0)); X=[U(x)]
    for i in range(1,m): v=X[-1]-T[i]*np.dot(X[-1],T[i]); X.append(U(v))
    X=np.array(X); Y=np.cross(T,X); a=2*np.pi*np.arange(n)/n; R=X[:,None]*np.cos(a)[None,:,None]+Y[:,None]*np.sin(a)[None,:,None]*flat
    V=[];N=[];F=[];o=0
    def skin(r,sg):
        nonlocal o
        V.append((P[:,None]+R*r).reshape(-1,3)); N.append((R*sg).reshape(-1,3)); i,j=np.meshgrid(np.arange(m-1),np.arange(n),indexing="ij"); a0=i*n+j; b0=i*n+(j+1)%n; c0=a0+n; d0=b0+n; f=np.concatenate([np.stack([a0,b0,d0],-1).reshape(-1,3),np.stack([a0,d0,c0],-1).reshape(-1,3)]); F.append((f if sg>0 else f[:,::-1])+o); o+=m*n
    skin(d/2,1)
    if di: skin(di/2,-1)
    for k,sg in((0,-1),(m-1,1)):
        if di: V.append(np.concatenate([P[k]+R[k]*d/2,P[k]+R[k]*di/2])); j=np.arange(n); f=np.concatenate([np.stack([j,(j+1)%n,n+(j+1)%n],-1),np.stack([j,n+(j+1)%n,n+j],-1)])[:,::-1]; c=2*n
        else: V.append(np.concatenate([P[k]+R[k]*d/2,P[k:k+1]])); j=np.arange(n); f=np.stack([j,(j+1)%n,np.full(n,n)],-1); c=n+1
        N.append(np.tile(T[k]*sg,(c,1))); f=f if (sg>0)!=bool(di) else f[:,::-1]; F.append(f+o); o+=c
    return np.concatenate(V),np.concatenate(N),np.concatenate(F),pi/4*(d*d-di*di)*e.L
def wire(id,name,mat,e,d,di=0.,group="shank",**k): raw(id,name,mat,*tubemesh(e,d,di,**k),group=group); return e
# ================================================================ the frame's inner face
def face_pt(s,x,z,off=6.5): return A3(x,s*L.width_at(x,z,off),z)
def face_n(s,x,z,off=6.5): a=face_pt(s,x+1,z,off)-face_pt(s,x-1,z,off); b=face_pt(s,x,z+2,off)-face_pt(s,x,z-2,off); n=U(np.cross(a,b)); return n if n[1]*s<0 else -n
def wall(s,x,z,d): return tuple(face_pt(s,x,z)+face_n(s,x,z)*d)       # a point d inside that face
def ex(loc,h=0.): p=np.array(tuple((loc*Pos(0,0,h)).position)); return p,np.array(tuple((loc*Pos(0,0,h+1)).position))-p
CLIPS=[]                                               # (side, hole in the frame, direction inwards) of every clip placed
TR=3.5; H=TR+1.5; KINDS=dict(trunk=(H,10.5),long=(H,13.),small=(3.1,7.4))
def clip_at(e,z,s,kind="trunk",back=False):
    t=e.tz(z); c=e.p(t); zd=e.d(t); zd=zd if zd[2]>0 else -zd; f=-1 if back else 1; n=face_n(s,c[0]+6*f,z); xd=A3(f,0,0)-n*n[0]*f; xd=U(xd-zd*xd.dot(zd)); h,sx=KINDS[kind]; l=Location(Plane(origin=tuple(c),z_dir=tuple(zd),x_dir=tuple(xd)))
    if ((l*Pos(0,1,0)).position.Y-c[1])*s>0: l=l*Rot(180,0,0)
    put("pclip_"+kind,l); put("lining_"+("small" if kind=="small" else "trunk"),l); q=l*Pos(sx,-h+1.8,0)*Rot(-90,0,0); put("screw_m2_5x7",q); p,d=ex(l*Pos(sx,-h,0)*Rot(-90,0,0)); CLIPS.append((s,*np.round(p,2).tolist(),*np.round(d,3).tolist()))
# ================================================================ small parts
def pclip(r,face,w,tab,sx,sd=2.7):
    ro=r+1.5; b=tube(ro,r+.6,w,-w/2)+Pos(tab/2,-face+.9,0)*Box(tab,1.8,w); b-=Pos((r+3+sx-3.6)/2,-face,0)*Box(max(.1,sx-6.6-r),2.,w+2) if sx-6.6-r>.5 else []; b-=cyl(r+.6,w+2,-w/2-1); b=chamf(b,1.6,b.edges().filter_by(Axis.Y).group_by(Axis.X)[-1]); return b-Pos(sx,-face,0)*Rot(90,0,0)*Cylinder(sd/2,20)
def lining(r,w): return turned([(r+.02,-w/2),(r+1.2,-w/2),(r+1.2,-w/2+.75),(r+.6,-w/2+.8),(r+.6,w/2-.8),(r+1.2,w/2-.75),(r+1.2,w/2),(r+.02,w/2)])
part("pclip_trunk","Cable clip for the trunk","steel",pclip,TR,H,7.,12.8,10.5); part("pclip_long","Cable clip for the trunk, long foot","steel",pclip,TR,H,7.,15.4,13.); part("pclip_small","Cable clip, small","steel",pclip,1.6,3.1,6.,10.4,7.4); part("lining_trunk","Rubber lining of the trunk clip","rubber",lining,TR,8.6); part("lining_small","Rubber lining of the small clip","rubber",lining,1.6,7.4)
part("screw_m2_5x7","Clip screw M2.5 x 7","steel_black",screw,2.5,7,"button")      # low head: the knee motor's leads pass over it
def tie(r):
    b=tube(r+.95,r+.02,2.5,-1.25); hd=chamf(Pos(0,r+1.9,0)*Box(4.5,3.4,4.),.35)-cyl(r+.5,6,-3)-Pos(.9,r+1.9,0)*Box(1.1,9,2.7); return b+hd+Pos(.9,r+3.7,0)*Rot(0,0,-8)*Box(.95,1.9,2.4)
def tie_at(e,t,r,turn=0): r=round(r,2); i=f"tie_{int(r*100)}"; (i in LIB) or part(i,f"Cable tie round {2*r:.1f} mm","nylon",tie,r); put(i,e.at(t,turn))
def ring_t():
    b=tube(2.5,1.3,.7)+box(4.6,2.9,.7,0,(3.7,0,0))-cyl(1.3,3,-1); return b+Pos(4.6,0,1.75)*Rot(0,90,0)*(cyl(1.85,4.2)-cyl(1.43,6,.8))
def ring_s(): return Pos(5.4,0,1.75)*Rot(0,90,0)*turned([(1.87,0),(2.25,0),(2.3,3),(1.85,4.2),(1.8,7.4),(1.42,7.6),(1.42,3.3),(1.87,3.2)])
part("ring_term","Ring terminal M2.5","copper_bar",ring_t); part("ring_sleeve","Shrunk sleeve on a ring terminal","heatshrink",ring_s); part("term_screw","Terminal screw M2.5 x 5","steel",screw,2.5,5,"button"); part("term_washer","Spring washer M2.5","steel",washer,2.5,True)
def ring_term(loc,stack=0):
    put("ring_term",loc); put("ring_sleeve",loc)
    if not stack: put("term_washer",loc*Pos(0,0,.7)); put("term_screw",loc*Pos(0,0,1.25))
    return ex(loc*Pos(5.5,0,1.75)*Rot(0,90,0))
def shrink(id,e,a,b,d,wall_=.45,mat="heatshrink",name="Shrunk sleeve",group="shank"): wire(id,name,mat,e.part(a,b),d+2*wall_,d+.06,group=group)
# ================================================================ plugs. Local z leaves the socket, x is the line of the ways; the mouth of the socket is z = 0
def nose_plug(w,t,h,nw,nt,nl,oy,n,p,bore,key):
    """straight plug: nose into the socket, wires leave along +z; key: width of the rib on +y that lets it in one way round only"""
    b=box(w,t,h,.5); b=chamf(b,.35,b.edges().group_by(Axis.Z)[-1])+box(nw,nt,nl+.6,.25,(0,oy,-nl)); key,kh=key if isinstance(key,tuple) else (key,.5); b+=Pos(0,oy+nt/2+kh/2-.2,0)*box(key,kh,nl*.8+.4,.1,(0,0,-nl*.8)) if key else []
    b-=[Pos((k-(n-1)/2)*p,oy,0)*Cylinder(bore/2,60) for k in range(n)]; return b-[Pos(s*w/2,0,h*q)*Box(.5,t*.6,h*.09) for s in(-1,1) for q in(.55,.75)]
def side_plug(w,t,h,nw,nt,nl,oy,n,p,bore,key,d):
    """angled plug: the wires leave sideways along +y, side by side"""
    b=box(w,t,h,.5); b=chamf(b,.35,b.edges().group_by(Axis.Z)[-1]); b=b+box(nw,nt,nl+.6,.25,(0,oy,-nl)) if nw else b; b+=box(key,.5,nl*.8+.4,.1,(0,oy+nt/2+.05,-nl*.8)) if key else []
    return b-[Pos((k-(n-1)/2)*p,oy,-nl-1)*cyl(bore/2,nl+1+h-.7) for k in range(n)]-[Pos((k-(n-1)/2)*p,oy,h-.9-d/2)*Rot(-90,0,0)*cyl(d/2+.05,40) for k in range(n)]
def sleeve(so,si,nl,top,sq): return (Pos(0,0,-nl+.15)*box(so,so,nl-.15+.0) + cyl(so/2,top) if sq else cyl(so/2,nl-.15+top,-nl+.15))-Pos(0,0,-nl)*box(si,si,nl+top*.45) if si>0 else cyl(so/2,nl+top-.15,-nl+.15)-cyl(-si/2,nl+top*.45,-nl)
#            words                                   way  w    t    h   nose w,t,l,off   n pitch bore key  sleeve o,i sq  wire
PG=dict(v6=("Signal plug, 6 way","s",9.8,4.2,4.6,8.9,2.5,3.,0.,6,1.25,1.,2.2,.96,.54,0,.9), v6a=("Signal plug, 6 way, angled","a",9.8,4.4,3.9,8.9,2.5,3.,0.,6,1.25,1.,2.2,.96,.54,0,.9),
 v4=("Signal plug, 4 way","s",7.3,4.2,4.6,6.4,2.5,3.,0.,4,1.25,1.,2.2,.96,.54,0,.9), v4a=("Signal plug, 4 way, angled","a",7.3,4.4,3.9,6.4,2.5,3.,0.,4,1.25,1.,2.2,.96,.54,0,.9),
 v2=("Brake plug, 2 way","s",7.3,4.2,4.8,6.2,2.5,3.,0.,2,2.5,1.5,2.2,1.46,.54,0,1.2), v2a=("Brake plug, 2 way, angled","a",7.3,4.6,4.3,6.2,2.5,3.,0.,2,2.5,1.5,2.2,1.46,.54,0,1.2), vp2a=("Power plug, 2 way, angled","a",10.2,5.,4.6,9.0,2.5,3.,0.,2,3.9,1.75,2.2,1.7,1.12,0,1.4),
 gh8=("Drive sensor plug, 8 way, angled","a",12.4,4.4,3.9,11.2,2.5,2.5,0.,8,1.25,1.,0,.96,.5,0,.9), ph3=("CAN plug, 3 way, angled","a",8.4,5.,4.6,7.8,3.6,5.6,0.,3,2.,1.5,0,1.46,.52,0,.9), xt2=("Drive power plug, 2 way, angled","a",12.4,5.6,5.6,11.2,3.1,7.,0.,2,5.,2.7,0,2.66,-2.02,0,2.5),
 k4=("Joint sensor plug, 4 way","s",7.4,3.6,4.4,5.4,2.,3.6,.2,4,1.25,1.,(2.2,.36),.96,.5,0,.9), a6=("Ankle joint sensor plug, 6 way","s",8.6,2.3,4.4,7.4,1.15,2.8,0.,6,1.25,.92,0,.88,.44,0,.8),
 lc=("Load cell plug, 6 way","s",7.2,3.3,4.6,6.,2.1,2.6,0.,6,1.,.86,1.7,.82,.44,0,.8),
 e7=("Knee motor sensor plug, 7 way, angled","a",10.,3.4,3.7,0,0,3.4,0.,7,1.25,.92,0,.66,.52,1,.8), e7a=("Ankle motor sensor plug, 7 way, angled","a",10.,3.4,3.7,8.4,1.55,3.,0.,7,1.25,.92,0,.88,.44,0,.8), b2=("Brake coil plug, 2 way","s",6.4,4.2,5.,0,0,3.8,0.,2,2.2,1.7,0,1.17,.94,1,1.2), m3=("Knee motor plug, 3 way","s",9.6,4.8,7.,0,0,4.8,0.,3,2.8,2.6,0,1.5,1.14,1,2.5))
for k,(nm,way,w,t,h,nw,nt,nl,oy,n,p,bo,key,so,si,sq,d) in PG.items():
    mat="plastic_black" if k in("vp2a","xt2","m3","lc","v2","v2a","b2") else "cable_white"
    if way=="a": part(k+"_plug",nm+": housing",mat,side_plug,w,t,h,nw,nt,nl,oy,n,p,bo,key,d)
    elif nl and not nw: part(k+"_plug",nm+": housing",mat,lambda w,t,h,n,p,bo:chamf(box(w,t,h,.6),.4)-[Pos((i-(n-1)/2)*p,0,0)*Cylinder(bo/2,60) for i in range(n)],w,t,h,n,p,bo)
    else: part(k+"_plug",nm+": housing",mat,nose_plug,w,t,h,nw,nt,nl,oy,n,p,bo,key)
    part(k+"_pin",nm+": crimped contact","pcb_gold" if d<1.5 else "brass",sleeve,so,si,nl,(h-.9-d-.05 if way=="a" else h*.45),sq)
    [LIB.__setitem__(k+x,(*LIB[k+x][:2],dict(b2="kbody",m3="kbody",e7="kbody",e7a="abody",lc="arod").get(k,"shank"),LIB[k+x][3])) for x in("_plug","_pin")]
# joints in the line, all in front: closed with the cooling plate held 45 mm in front of the leg. poles, pitch, width, thickness, half length, bore, pin
JO=dict(j3=("Knee motor joint, 3 pole",3,3.1,10.2,4.6,8.,2.5,1.5),j2=("Battery joint, 2 pole",2,4.2,8.8,4.8,7.4,2.9,2.),j8=("Knee sensor joint, 8 pole",4,1.27,6.6,4.2,7.,1.,.5))
def jhalf(n,p,w,t,h,b,two):
    q=chamf(box(w,t,h,.8),.35)-[Pos((i-(n-1)/2)*p,y,-1)*cyl(b/2,h+2) for i in range(n) for y in((-.75,.75) if two else(0,))]; return q-Pos(w/2,t/2,h/2)*Rot(0,0,45)*Box(1.,1.,h+2)      # one corner cut: seen and felt, which way round the halves meet
def jhalf2(n,p,w,t,h,b,two):
    """each contact of this half holds two wires, one to each stage: behind the contact the bores are open to both sides"""
    return jhalf(n,p,w,t,h,b,two)-[Pos((i-(n-1)/2)*p,0,3.4)*box(2.2,t+2,h) for i in range(n)]
for k,(nm,n,p,w,t,h,b,dp) in JO.items():
    part(k+"_plug",nm+": half with pins","plastic_black",jhalf2 if k=="j2" else jhalf,n,p,w,t,h,b,k=="j8"); part(k+"_sock",nm+": half with sockets","plastic_black",lambda *a:Rot(0,0,180)*mirror(jhalf(*a),Plane.YZ),n,p,w,t,h,b,k=="j8")
    part(k+"_pin",nm+": pin contact","brass",lambda h,b,dp:cyl(b/2-.03,h-4.2,.2)-cyl(b/2-.25,h,2.)+cyl(dp/2,h*.5+.5,-h*.5),h,b,dp); part(k+"_con",nm+": socket contact","brass",lambda h,b,dp:cyl(b/2-.03,h-4.2,.2)-cyl(dp/2+.02,h*.5+1.,-1.),h,b,dp)
def joint(k,at,to,row):
    """to: way from the leg's half to the stage's half. Returns the starts of the wires at the leg's half and at the stage's half"""
    nm,n,p,w,t,h,b,dp=JO[k]; l=Location(Plane(origin=at,z_dir=to,x_dir=row)); m=l*Rot(180,0,0); xy=[((i-(n-1)/2)*p,y) for y in((-.75,.75) if k=="j8" else(0,)) for i in range(n)][:7]      # the eighth pole stays empty
    put(k+"_plug",l); put(k+"_sock",m); put(k+"_pin",*[l*Pos(x,y,0) for x,y in xy]); put(k+"_con",*[m*Pos(x,-y,0) for x,y in xy]); return [ex(m*Pos(x,-y,h-3.9)) for x,y in xy],[ex(l*Pos(x,y,h-3.9)) for x,y in xy]
AMX=-35.4                                                                # degrees between the plug's row and the way its wires leave: forwards in the leg, side by side with 2.7 between them
AL=9.0                                                                     # height at which the housing is parted: contacts with their bent wires are laid in from above, then the lid clicks on
def am_body(): return chamf(box(15.6,6.4,9.9,1.2),.5)+Pos(2.6,-3.2,5.4)*box(13.4,3.,4.5,.6)
def am_plug():
    b=am_body()-Pos(0,0,AL)*box(40,40,10); b=b+[Pos(q,0,-5)*cyl(1.5,5.5) for q in(-4.7,0,4.7)]-[Pos(q,0,-6)*cyl(.93,12.2)+Pos(q,0,0)*cyl(1.29,20,-.1) for q in(-4.7,0,4.7)]
    return b-[Pos(q,0,0)*Rot(0,0,AMX)*(Pos(0,0,7.6)*Rot(0,90,0)*cyl(1.,30)+Pos(15,0,7.6)*box(30,2.,5)) for q in(-4.7,0,4.7)]
def am_lid(): return am_body()&Pos(0,0,AL+.03)*box(40,40,10)
part("am3_plug","Ankle motor plug, 3 way, angled: housing","plastic_black",am_plug,group="abody"); part("am3_lid","Ankle motor plug: lid over the contacts","plastic_black",am_lid,group="abody"); part("am3_pin","Ankle motor plug: spring contact","brass",lambda:cyl(1.27,6.,.0)-cyl(.92,5.9,-.1),group="abody")
GRP=dict(b2="kbody",m3="kbody",e7="kbody",am3="abody",e7a="abody",lc="arod")          # plugs that swing with what they sit in
def plug(k,loc,ways=None):
    """places a plug; returns the start of each wire: (point, direction)"""
    if k=="am3": put("am3_plug",loc); put("am3_lid",loc); put("am3_pin",*[loc*Pos(q,0,0) for q in(-4.7,0,4.7)]); return [ex(loc*Pos(q,0,7.6)*Rot(0,0,AMX)*Rot(0,90,0),1.) for q in(-4.7,0,4.7)]
    nm,way,w,t,h,nw,nt,nl,oy,n,p,bo,key,so,si,sq,d=PG[k]; put(k+"_plug",loc); X=[(i-(n-1)/2)*p for i in(ways or range(n))]; put(k+"_pin",*[loc*Pos(x,oy,0) for x in X])
    return [ex(loc*Pos(x,oy+so/2,h-.9-d/2)*Rot(-90,0,0)) for x in X] if way=="a" else [ex(loc*Pos(x,oy,0),h*.45+.02) for x in X]
# ================================================================ where the neighbours' sockets are
def places(mod,id):
    for p in json.load(open(os.path.join(HERE,"out",mod+".json")))["parts"]:
        if p["id"]==id: return [Location(Plane(origin=(t[3],t[7],t[11]),x_dir=(t[0],t[4],t[8]),z_dir=(t[2],t[6],t[10]))) for t in p["T"]]
    raise SystemExit(f"no {mod}/{id}")
PORTS={p["name"]:p for p in json.load(open(os.path.join(HERE,"ports-boards.json")))["ports"]}
def at_port(name,flip=0): q=PORTS[name]; return Location(Plane(origin=q["at"],z_dir=q["out"],x_dir=q["wide"]))*Rot(0,0,180*flip)
KD_,AD_=kdrive_at(0),adrive_at(0)
def drive_port(mod,id): q=places(mod,id)[0]; return q
S=dict(m3=drive_port("kdrive","motor_plug")*Rot(0,0,90),b2=drive_port("kdrive","brake_plug")*Rot(0,0,90),e4=drive_port("kdrive","encoder_plug")*Rot(0,0,-90),
 am3=AD_*Rot(0,0,145.3)*Pos(29.2,0,-33)*Rot(180,0,0)*Rot(0,0,90),e6=places("adrive","enc_conn")[0]*Pos(3.2,0,1.55)*Rot(0,90,0)*Rot(0,0,-90),
 lc=places("spring","cell_plug_pin")[0]*Pos(2.5,0,4.6),a6=Location(tuple(np.mean([tuple(q.position) for q in places("ankle","sensor_contact")],0)+A3(0,-.2,2.2))),ka=places("knee","sensor_connector")[0]*Pos(0,0,5))
# ================================================================ laying a cable
def rwhere(e):
    q=e.p(np.linspace(0,1,max(8,int(e.L/1.5)))); a=np.diff(q,axis=0); l=np.linalg.norm(a,axis=1); w=np.arccos(np.clip((a[1:]*a[:-1]).sum(1)/(l[1:]*l[:-1]),-1,1))/((l[1:]+l[:-1])/2); i=int(w.argmax()); return round(1/max(w[i],1e-6),1),q[i+1].round(1).tolist(),round(float(l[:i+1].sum()))
WH={}; OPEN=[]; LG=["shank"]
def tray_notched():
    """the main board's tray with the notches asked for in both side walls (x 8.5 to 16.5, z 254 to the top), as long as its file has none. [] when it has"""
    import manifold3d as m3
    p=[q for q in json.load(open(os.path.join(HERE,"out","boards.json")))["parts"] if q["id"]=="tray"][0]; Z=np.load(os.path.join(OUT,"boards.npz")); T=np.array(p["T"][0]).reshape(3,4); V=Z["tray:v"]@T[:,:3].T+T[:,3]; u,k=np.unique((V*2e3).round().astype("i8"),axis=0,return_inverse=True); f=k.ravel()[Z["tray:f"]]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; M=m3.Manifold(m3.Mesh64(u/2e3,f.astype("u8")))
    B=[m3.Manifold.cube([7.,3.8,30.]).translate([8.5,y,254.]) for y in(27.6,-31.4)]; lost=sum((M^b).volume() for b in B)
    if lost<60: return []
    print(f"tray: drawn with the notches asked for ({lost:.0f} mm3 taken)"); q=(M-B[0]-B[1]).to_mesh64(); return [("shank",np.asarray(q.vert_properties)[:,:3][np.asarray(q.tri_verts)])]
NOTCH=tray_notched()
def pack_box():
    """the pack slides along its right wall (outside at y -31) when it is changed: nothing of mine nearer than half a millimetre between z 286 and 431"""
    q=[(x,y,z) for x in(.2,25.) for y in(-31.5,-20.) for z in(286.,431.)]; f=[(0,1,3),(0,3,2),(4,6,7),(4,7,5),(0,4,5),(0,5,1),(2,3,7),(2,7,6),(0,2,6),(0,6,4),(1,5,7),(1,7,3)]; return [("shank",np.array([[q[i] for i in t] for t in f],float))]
PACK=pack_box()
F_=[None]; LAID=[]; TAB=[]; WAYS=os.path.expanduser("~/v2/loom/ways"); os.makedirs(WAYS,exist_ok=True); BEND=[]; RN={1:0,2:.55,3:.62,4:.75,6:1.05,7:1.17}
STAMP=hashlib.md5(b"".join(open(os.path.join(OUT,m+".npz"),"rb").read()+open(os.path.join(HERE,"out",m+".json"),"rb").read() for m in L.MODULES if m not in("loom","foot"))+inspect.getsource(W).encode()).hexdigest()
def field():
    if F_[0] is None: F_[0]=W.Field(skip=("loom",),drop=lambda m,i:i=="air_wall_foam" or (i=="tray" and bool(NOTCH)),extra=[*NOTCH,*PACK])      # the foam in the wall is slit and laid round the cables
    return F_[0]
SHUT=[]                                                                  # (cables that belong to the plug, points in its body, half its thickness)
def shut(own,loc,w,t,h): SHUT.append((own,np.array([tuple((loc*Pos(x,0,z)).position) for z in np.arange(t/2,h+.01,1.5) for x in np.linspace(-w/2+t/2,w/2-t/2,max(2,int(w)))]),t/2))
shut(("ankle_phase",),S["am3"],15.6,6.4,9.9); shut(("ankle_enc",),S["e6"],10.,3.4,3.7); shut(("brake_lead",),S["b2"],6.4,4.2,5.); shut(("knee_phase",),S["m3"],9.6,4.8,7.); shut(("knee_enc",),S["e4"],10.,3.4,3.7)
for o_,q_,w_ in(("spine","main_knee_node",9.8),("knee_angle","main_knee_angle",7.3),("load_cell","main_load_cell",7.3),("brake_lead","main_brake",7.3),("ankle_angle","main_ankle_angle",9.8),(("knee_can","ankle_can"),"main_drives_can",7.3),("fan_left","main_fan_left",7.3),("fan_right","main_fan_right",7.3),("heat_","main_frame_heat",7.3),("spine","node_trunk",9.8),("node_supply","node_supply",10.2),("thigh","node_thigh",7.3)): shut(o_ if isinstance(o_,tuple) else (o_,),at_port(q_),w_,4.4,3.9)
JOWN=dict(j3=("knee_lead","knee_phase"),j2=("pack_","knee_power","ankle_power"),j8=("knee_enc","knee_sens"))
for k_,at_,to_,ro_ in(("j3",(12.2,-3.5,244.2),(0,1,0),(1,0,0)),("j2",(2.6,3.5,244.2),(0,-1,0),(1,0,0)),("j8",(14.2,0.,256.),(0,1,0),(0,0,1))):      # the joints in front: known to every cable, also to those laid before them
    l_=Location(Plane(origin=at_,z_dir=to_,x_dir=ro_)); [shut(JOWN[k_],q_,JO[k_][3],JO[k_][4],JO[k_][5]) for q_ in(l_,l_*Rot(180,0,0))]
SHUT.append((("none",),np.array([(x,-23.7,263.4) for x in np.arange(6.5,12.,1.)]),2.8))      # the main board's upper right screw, half a millimetre round it
mean=lambda E:(np.mean([q[0] for q in E],0),U(np.mean([q[1] for q in E],0)))
def way(id,A,B,via,od,d,slack=0.,hold=(),brk=14.,avoid=True,bend=0.,given=None,**k):
    if given is not None: LAID.append((id,np.asarray(given,float),od)); r,g,p,w=W.report(field(),given,od/2); print(f"  {id}: {W.length(given):.0f} mm, given line, bend {W.radius(given):.1f} (least {3*od:.1f}), nearest solid {g:.2f} at {p} {w}",flush=True); return np.asarray(given,float)
    a,da=mean(A); b,db=mean(B); R=3.5*od if len(A)>1 else 3.6*d; Rb=3.3*d+od*.3; R=bend or R; Rb=max(Rb,bend); k={**k,**({"bend":bend} if bend else {})}; key=os.path.join(WAYS,id+"_"+keep.key(W.route,inspect.getsource(way),inspect.getsource(field),NOTCH,PACK,repr((STAMP,a.round(3),da.round(3),b.round(3),db.round(3),via,od,d,slack,hold,brk,[(q[0],q[1].round(2).tolist()) for q in LAID] if avoid else 0,[q[1].round(1).tolist() for q in SHUT],k)))+".pkl")
    if keep.ON and os.path.exists(key): P=pickle.load(open(key,"rb"))
    else:
        P=W.route(field(),a,da,b,db,via,od/2,R,hold=hold,slack=slack,Rb=Rb,brk=brk,others=[(q[1],q[2]/2) for q in LAID]+[(q,t) for o,q,t in SHUT if not id.startswith(o)] if avoid else (),**{q:v for q,v in k.items() if q!="bend"}); pickle.dump(P,open(key,"wb"))
        r,g,p,w=W.report(F_[0],P,od/2); print(f"  {id}: {W.length(P):.0f} mm, bundle bend {W.radius(P,skip=brk):.1f} (least {3*od:.1f}), at the plugs {W.radius(P):.1f}, nearest solid {g:.2f} at {p} {w}",flush=True)
    LAID.append((id,P,od)); return P
END=12.
def lay(id,j,nm,mat,e,d,moves,tails=(0,0)):
    """one wire. Where an end sits on something that swings, the first 12 mm are drawn as a piece of their own in that group: in the leg it is one wire"""
    a=END/e.L if moves[0]!="shank" else tails[0]/e.L; b=1-END/e.L if moves[1]!="shank" else 1.-tails[1]/e.L; wire(id+j,nm,mat,e.part(a,b) if a or b<1 else e,d,group=LG[0])
    for x,t,(u,v) in(("a",tails[0],(0,a)),("b",tails[1],(b,1))):      # the stretch in front of a board: tied back until the board is in, so it arrives by its own step
        if t: wire(f"{id}_tail{x}{j or '_1'}",nm+f", last {t:.0f} mm at the board",mat,e.part(u,v),d)
    if a and not tails[0]: wire(id+"_end"+(j or "_1"),nm+", first 12 mm, swings with its plug",mat,e.part(0,a),d,group=moves[0])
    if b<1 and not tails[1]: wire(id+"_end"+(j or "_1"),nm+", last 12 mm, swings with its plug",mat,e.part(b,1),d,group=moves[1])
def cable(id,nm,A,B,via,d=.9,cols=("cable_red","cable_black","cable_blue","cable_white","cable_orange","cable_black"),ties=(),sleeve=(),turn=None,group="shank",moves=("shank","shank"),fade=13.,tails=(0,0),**k):
    """single wires from the starts A to the starts B round one way; they turn round each other so that each arrives at its own contact"""
    n=len(A); r=RN[n]*d*1.08; od=2*r+d; k.setdefault("brk",14. if n>1 else 1.); P=way(id,A,B,via,od,d,**k); brk=k.get("brk",14.); turn=turn or 12*od; e=Path(W.resample(P,max(6,len(P)//2))); TAB.append((id,od,d,n,brk,moves,[list(q[0]) for q in k.get("hold",())])); least=9e9
    if n==1: lay(id,"",nm,cols[0],e,d,moves,tails); least=e.rmin()
    else:
        m=max(12,int(e.L/2.4)); t=np.linspace(0,1,m); Q=e.p(t); T=np.gradient(Q,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; w0=A[-1][0]-A[0][0]; X=[U(w0-T[0]*w0.dot(T[0]))]
        for i in range(1,m): v=X[-1]-T[i]*np.dot(X[-1],T[i]); X.append(U(v))
        X=np.array(X); Y=np.cross(T,X); g=np.array([2*np.pi*(i+.5)/n for i in range(n)]); sl=np.empty(n,int); sl[range(n)]=np.argsort(np.cos(g)-1e-3*np.sin(g)); w1=B[-1][0]-B[0][0]; end=np.arctan2(w1@Y[-1],w1@X[-1]); tw=end+2*np.pi*round((2*np.pi*e.L/turn-end)/(2*np.pi)); s=t*e.L
        for i in range(n):
            h=g[sl[i]]+tw*np.clip((s-fade)/(e.L-2*fade),0,1); u=lambda x:np.clip(x,0,1)**2*(3-2*np.clip(x,0,1)); wa,wb=1-u(s/fade),1-u((e.L-s)/fade); oa,ob=A[i][0]-Q[0],B[i][0]-Q[-1]; k_=1-wa-wb      # near a plug: from the place in the row to the place in the bundle, along the bundle's own curve
            q=Q+X*(k_*r*np.cos(h)+wa*(oa@X[0])+wb*(ob@X[-1]))[:,None]+Y*(k_*r*np.sin(h)+wa*(oa@Y[0])+wb*(ob@Y[-1]))[:,None]; j=(s>1.5)&(s<e.L-1.5); p=Path([A[i][0],*q[j],B[i][0]],A[i][1],-A3(*B[i][1])); lay(id,f"_{i+1}",f"{nm}, wire {i+1}",cols[i%len(cols)],p,d,moves,tails); least=min(least,p.rmin()); WH.setdefault(id,[]).append(rwhere(p))
    BEND.append((id,round(W.radius(P,skip=brk),1),round(3*od,1),round(least,1),round(3*d,1),round(e.L)))
    for j,x in enumerate(ties): tie_free(e,x if x<1 else x/e.L,od/2+.02)
    for j,(x,y,mat) in enumerate(sleeve): shrink(f"{id}_sleeve{j+1}",e,x,y,od+.1,.3,mat,nm+": "+("braided sleeve" if "braid" in mat else "shrunk sleeve"),group)
    return e
def solo(ids,nm,A,B,via,d,cols,**k):
    """thick wires, each its own way"""
    return [cable(f"{ids}_{i+1}",f"{nm} {i+1}",[A[i]],[B[i]],via[i],d=d,cols=(cols[i],),**k) for i in range(len(A))]
def tie_free(e,t,r):
    """a tie whose head looks to the side with most room"""
    a=max(range(0,360,15),key=lambda a:float(field().dist(np.array([tuple((e.at(t,a)*Pos(x,r+h,0)).position) for x in(-2,2) for h in(1.5,3.5)]))[0].min())); tie_at(e,t,r,turn=a)
# ================================================================ right frame: the trunk in its sleeve and clips
part("pclip_far","Cable clip for the trunk, longest foot","steel",pclip,TR,H,4.2,20.2,17.); part("lining_far","Rubber lining of the narrow trunk clip","rubber",lining,TR,5.8); KINDS["far"]=(H,17.)
NEWL=[(8.,373.),(9.,422.)]                                                # left frame: the fan's collar needs the old places; asked of the frame's owner, used from here until its file has them
def inserts(s):
    r=[q for q in places("frame","clip_insert") if q.position.Y*s>0]
    if s>0 and not all(any(abs(q.position.X-x)<.6 and abs(q.position.Z-z)<.6 for q in r) for x,z in NEWL): r=[on_axis(tuple(face_pt(1,x,z)),tuple(-face_n(1,x,z)),(0,0,1)) for x,z in NEWL]; print("left clip holes: planned places",[(np.round(tuple(q.position),2).tolist(),np.round(ex(q)[1],3).tolist()) for q in r])
    return r
def on_insert(kind,s,z,front=False):
    """a clip screwed on the frame's own insert nearest to z on that side: (place, middle of its loop, direction of the cable)"""
    q=min(inserts(s),key=lambda q:abs(q.position.Z-z)); p,n=ex(q); n=-n; up=U(A3(0,0,1)-n*n[2])*(-1 if front else 1); X=np.cross(n,up); h,sx=KINDS[kind]; c=p+n*(h+dict(long=.52,trunk=.34,far=.26,small=.16)[kind])-X*sx      # the frame is curved: the foot stands on its two edges
    return Location(Plane(origin=tuple(c),x_dir=tuple(X),z_dir=tuple(up))),c,up
def clip(kind,s,z,front=False):
    """front: the foot points forwards, so the clip hangs upside down"""
    l,c,u=on_insert(kind,s,z,front); h,sx=KINDS[kind]; put("pclip_"+kind,l); put("lining_"+(kind if kind in("small","far") else "trunk"),l); q=l*Pos(sx,-h+1.8,0)*Rot(-90,0,0); put("screw_m2_5x7",q); CLIPS.append((kind,s,*c.round(1).tolist()))
ST=[(297,"far"),(327,"trunk"),(356,"trunk"),(386,"long"),(415,"trunk")]; TC=[on_insert(k,-1,z) for z,k in ST]            # the insert at z 267 stays empty: the boards' tray stands over it
for z,k in ST: clip(k,-1,z)
TRK=Path([tuple(TC[0][1]-TC[0][2]*11),*[tuple(c+u*k) for _,c,u in TC for k in(-4.5,0,4.5)],tuple(TC[-1][1]+TC[-1][2]*12)])
wire("trunk_right","Trunk on the right frame, braided sleeve","braid_nylon",TRK,2*TR,2*TR-.7)
for i,(a,b) in enumerate(((0,6/TRK.L),(1-6/TRK.L,1))): shrink(f"trunk_end_{i+1}",TRK,a,b,2*TR,.45)
for z in(306,318,345.5,365,377,396,406): tie_free(TRK,TRK.tz(z),TR)      # with the clips never more than 19 mm apart (NASA-STD-8739.4A, table 9-1)
SHUT.append((("spine","knee_angle","node_supply"),np.array([TRK.p(t) for t in np.linspace(0,1,60)]),TR+.45)); SHUT.append((("spine","knee_angle","node_supply"),np.array([tuple((l_*Pos(x,-KINDS[k][0]+1.2,z_)).position) for (z,k),(l_,_,_) in zip(ST,TC) for x in np.arange(2,KINDS[k][1]+3,1.5) for z_ in(-2.5,0,2.5)]),1.3))      # hose and clip feet
def intrunk(off,a):
    """points inside the sleeve, `off` from its middle at angle a (0 forwards, 90 inwards), with their direction: the way of a bundle through the trunk"""
    r=[]
    for z in(289,297,304,312,320,327,334,341,349,356,363,371,379,386,393,401,408,415,425): t=TRK.tz(z); c,d=TRK.p(t),TRK.d(t); x=U(A3(1,0,0)-d*d[0]); n=np.cross(d,x); n=n if n[1]>0 else -n; r.append((tuple((c+x*off*cos(radians(a))+n*off*sin(radians(a))).round(2)),tuple(d.round(4))))
    return r
# ================================================================ the cables. P(name): plug in a board's socket; the way is a list of hints from the first end to the second
def P(k,name,flip=0,ways=None): r=plug(k,at_port(name,flip),ways); return r[::-1] if flip else r
C6=("cable_red","cable_black","cable_blue","cable_white","cable_orange","cable_black"); PW=("cable_red","cable_black")
TA=[(-1.5,-36.5,247)]                                                  # below the trunk's lower end
IN=True                             # all four sockets of the top row between the posts
# --- through the right trunk
v,h=zip(*intrunk(1.5,135)); cable("spine","Knee node to main board",P("v6a","node_trunk"),P(*(("v6a","main_knee_node",1) if IN else ("v6","main_knee_node"))),[(27,-33.5,453),(18,-34.3,450),(8,-35.5,446),*v[::-1],(1,-34,272),(8,-32.8,263),(13.5,-29,258),(16.5,-24,258.5),(16.8,-22.6,264)],hold=list(zip(v,h)),ties=(.8,),slack=3.,tails=(46,38))
v,h=zip(*intrunk(1.78,255)); cable("knee_angle","Knee joint sensor cable",plug("k4",S["ka"]),P("v4a","main_knee_angle",1),[(0,-35.6,461),(1,-36.5,448),*v[::-1],(0,-35,274),(8,-32.4,268),(13,-29,256),(14.5,-20,254.5),(16.5,-10.5,255),(16.8,-9.4,263)],hold=list(zip(v,h)),cols=("cable_red","cable_black","cable_white","cable_blue"),tails=(0,38))
# --- tails of the knee drive: plugged in on its own bench. Up out of the socket, back and down between the can and the right frame, forwards under the main board
b=P("v2a","main_brake",1) if IN else P("v2","main_brake"); cable("brake_lead","Brake lead",plug("b2",S["b2"]),b,[(-7.3,-28.5,286.5),(-13.5,-33.5,286),(-13,-35,272),(-3,-30,258),(0,-20,254),(0,10,254),(1,26,257),(4,33.5,262),(12,32.5,266),(15,26,265),(16.8,18.4,266),(16.8,13,267.4)],d=1.0,cols=("cable_orange","cable_black"),brk=18.,fade=17.,ties=(.3,),tails=(0,38),moves=("kbody","shank"))
def order(E,mod,id):
    """the starts of a plug's wires in the order of the socket's contacts 1, 2, 3.. in the neighbour's file"""
    c=[A3(*q.position) for q in places(mod,id)]; m=np.mean(c,0); w=U(c[0]-m); return sorted(E,key=lambda e:-float(e[0]@w))
def pads(name,ways,pitch,d,out):
    """bare ends soldered on a stage's pads, counted along `wide`; the wire leaves flat along `out`"""
    q=PORTS[name]; w=A3(*q["wide"]); return [(A3(*q["at"])+A3(*q["out"])*(d/2-.1)+w*(i*pitch),A3(*out)) for i in ways]
C7=("cable_orange","cable_red","cable_blue","cable_white","cable_green","cable_yellow","cable_black"); C7=tuple(c if c in MATS else "cable_white" for c in C7)       # contact 1 to 7: winding sensor, 3.3 V (shared with that sensor's second lead), clock, data from the chip, data to it, select, ground
def inner(x,z):
    """y of the left frame's inner face at x, z: first hit of a line along +y on the frame's own mesh"""
    if not hasattr(inner,"t"):
        p=[q for q in json.load(open(os.path.join(HERE,"out","frame.json")))["parts"] if q["id"]=="frame_left"][0]; Z=np.load(os.path.join(OUT,"frame.npz")); v,f=[Z["frame_left:"+k] for k in"vf"]; T=np.array(p["T"][0]).reshape(3,4); inner.t=(v@T[:,:3].T+T[:,3])[f]
    A,B,C=[inner.t[:,i][:,(0,2)] for i in range(3)]; q=np.array([x,z]); cr=lambda u,w:u[:,0]*w[:,1]-u[:,1]*w[:,0]; d=cr(B-A,C-A); d=np.where(abs(d)<1e-9,np.nan,d); a,b,c=cr(B-q,C-q)/d,cr(C-q,A-q)/d,cr(A-q,B-q)/d; m=(a>=0)&(b>=0)&(c>=0); y=(inner.t[:,0,1]*a+inner.t[:,1,1]*b+inner.t[:,2,1]*c)[m]; y=y[y>34]; return float(y.min()) if len(y) else 99.
# --- thigh cable: from the knee node along the left frame to a hole in it, through the round cap's channel into one flat coil round the knee's axis (v2/loom_coil.py), through the end cap, the shaft and the pyramid (v2/loom_thigh.py) up to a plug in the load cell's middle bore
import loom_thigh as TH; import manifold3d as _m3
CT=("cable_red","cable_black","cable_blue","cable_white"); DT=.6; RY=[(i-1.5)*.78 for i in range(4)]; CO=TH.COIL; HO=TH.out(); TP=TH.top()["line"]
row_=lambda P,d:[(A3(P[0],P[1]+y,P[2]),U(A3(*d))) for y in RY]
def square(P,t,d):
    """four wires side by side in a round bundle, cut across at P; d: the way each end leaves"""
    x=U(np.cross(t,(1.,0,0) if abs(t[0])<.9 else (0,0,1.))); y=np.cross(t,x); r=RN[4]*DT*1.08; return [(A3(*P)+r*(np.cos(a)*x+np.sin(a)*y),A3(*d)) for a in np.pi/2*(np.arange(4)+.5)]
def jacket(P,w=.8,h=3.35,d=.63):
    """the coil's cover: one band round the four wires, standing on edge, with a tunnel for each"""
    c=lambda x,y,r,n,sg:np.array([(x+r*np.cos(sg*2*np.pi*i/n),y+r*np.sin(sg*2*np.pi*i/n)) for i in range(n)]); q=.3; box_=np.concatenate([[(sx*(w/2-q)+q*np.cos(a),sy*(h/2-q)+q*np.sin(a)) for a in np.radians(np.array([0,45,90])+o)] for sx,sy,o in((1,1,0),(-1,1,90),(-1,-1,180),(1,-1,270))]); loops=[box_]+[c(0,y,d/2,10,-1) for y in RY]
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1)[:,None]; Y=A3(0,1,0); X=np.cross(Y,T); m=len(P); V=[];N=[];F=[];o=0
    for l in loops:
        n=len(l); V.append((P[:,None]+X[:,None]*l[None,:,:1]+Y*l[None,:,1:]).reshape(-1,3)); e=np.roll(l,-1,0)-np.roll(l,1,0); nn=np.c_[e[:,1],-e[:,0]]; nn/=np.linalg.norm(nn,axis=1)[:,None]; N.append((X[:,None]*nn[None,:,:1]+Y*nn[None,:,1:]).reshape(-1,3)); i,j=np.meshgrid(np.arange(m-1),np.arange(n),indexing="ij"); a=i*n+j; b=i*n+(j+1)%n; F.append(np.concatenate([np.stack([a,b,b+n],-1).reshape(-1,3),np.stack([a,b+n,a+n],-1).reshape(-1,3)])+o); o+=m*n
    al=np.concatenate(loops); tri=np.asarray(_m3.triangulate([l.astype(float) for l in loops]))
    for k,sg in((0,-1),(m-1,1)): V.append(P[k]+X[k]*al[:,:1]+Y*al[:,1:]); N.append(np.tile(T[k]*sg,(len(al),1))); F.append((tri if sg>0 else tri[:,::-1])+o); o+=len(al)
    L_=np.linalg.norm(np.diff(P,axis=0),axis=1).sum(); V,N,F=map(np.concatenate,(V,N,F)); t=V[F]; vol=np.einsum("ij,ij->i",t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
    if vol<0: F=F[:,::-1]
    return V,N,F,abs(vol)
CP=Path(CO); COt=[U(CO[1]-CO[0]),U(CO[-1]-CO[-2])]
for i,y in enumerate(RY): wire(f"thigh_{i+1}",f"Thigh cable, coil under the round cap, wire {i+1}",CT[i],Path(CO+A3(0,y,0)),DT)
raw("thigh_band","Thigh cable: slippery band round the four wires of the coil","cable_white",*jacket(CP.p(np.linspace(.002,.998,240))))
CE=[U(HO[1]-HO[0]),U(HO[-1]-HO[-2])]
cable("thigh_out","Thigh cable, from the coil through the round cap's channel into the frame",row_(HO[0],CE[0]),square(HO[-1],CE[1],-CE[1]),[],d=DT,cols=CT,fade=6.,brk=3.,given=HO)
cable("thigh_low","Thigh cable, knee node to the hole in the frame",P("v4a","node_thigh",1),square(HO[-1],CE[1],CE[1]),[(27,33.5,453),(18,34,452),(5,34.5,457),(-9,34.5,467),(-21,33.,476),(-28,31.,484)],d=DT,cols=CT,slack=1.,sleeve=[(.36,.96,"braid_nylon")])
LG[0]="thigh"; LJ=Location(Plane(origin=(0,0,TH.ZP+6),z_dir=(0,0,1),x_dir=(1,0,0))); LK=LJ*Rot(180,0,0); JC=(4,1.25,7.3,4.2,6.,1.,False)
part("cell_joint_plug","Load cell joint in the line, 4 pole: half with pins","plastic_black",jhalf,*JC,group="thigh"); part("cell_joint_sock","Load cell joint in the line, 4 pole: half with sockets","plastic_black",lambda *a:Rot(0,0,180)*mirror(jhalf(*a),Plane.YZ),*JC,group="thigh")
part("cell_joint_pin","Load cell joint: pin contact","pcb_gold",lambda:cyl(.46,2.6,.2)-cyl(.32,3.,1.6)+cyl(.2,4.4,-2.6),group="thigh"); part("cell_joint_con","Load cell joint: socket contact","pcb_gold",lambda:cyl(.46,3.6,.2)-cyl(.22,3.4,-.2),group="thigh")
JX=[(i-1.5)*1.25 for i in range(4)]; put("cell_joint_plug",LJ); put("cell_joint_sock",LK); put("cell_joint_pin",*[LJ*Pos(x,0,0) for x in JX]); put("cell_joint_con",*[LK*Pos(x,0,0) for x in JX])
cable("thigh_top","Thigh cable, coil to the load cell, through end cap, shaft and pyramid",row_(TP[0],TP[1]-TP[0]),[ex(LJ*Pos(x,0,-3.9)*Rot(180,0,0)) for x in JX],[],d=DT,cols=CT,fade=6.,brk=3.,given=np.r_[TP[TP[:,2]<TH.ZP-1.],[[0,0,TH.ZP-1.],[0,0,TH.ZP+2.1]]],group="thigh",sleeve=[(.266,.975,"braid_nylon")])
QD=U(A3(1,1,0)); CS=U(A3(-1,1,0)); CP_=lambda r,q:QD*r+CS*q+A3(0,0,592.25); cw=np.linspace(0,np.pi/2,40); CL=np.r_[[QD*r+A3(0,0,592.3) for r in np.linspace(18,4.9,60)],[QD*4.8*(1-np.sin(a))+A3(0,0,587.5+4.8*np.cos(a)) for a in cw],[A3(0,0,z) for z in np.linspace(587.3,TH.ZP+9.9,16)]]
cable("cell_lead","Load cell's own four wires, from its ring board to the joint",[(CP_(18.6,-2.7),-QD),(CP_(17.4,-2.),-QD),(CP_(17.4,2.),-QD),(CP_(18.6,2.7),-QD)],[ex(LJ*Pos(x,0,3.9)) for x in JX],[],d=DT,cols=CT,fade=6.,brk=3.,given=CL,group="thigh")
wire("cell_potting","Potting of the load cell's radial hole","silicone",Path([tuple(QD*r+A3(0,0,592.4)) for r in(7.,9.,11.,12.5)]),2.96,1.75,group="thigh")
def shaft_plug():
    """turned about its own axis: three lips in the shaft's 11 mm bore, drawn squeezed; free size of the lips 11.8"""
    return turned([(.79,0),(5.2,0)]+[(5.5 if i%2 else 5.2,z) for i,z in((0,1.),(1,1.4),(1,2.4),(0,2.8),(0,3.7),(1,4.1),(1,5.1),(0,5.5),(0,6.4),(1,6.8),(1,7.8),(0,8.2))]+[(5.2,9.1),(.79,9.1)])
part("shaft_seal","Silicone plug moulded on the thigh cable, in the shaft's bore","silicone_dark",shaft_plug,group="thigh"); put("shaft_seal",Pos(0,30.3,500)*Rot(-90,0,0))
part("frame_seal","Silicone plug moulded on the thigh cable, in the left frame's hole","silicone_dark",lambda:cyl(2.,7.4)+(cyl(2.7,.8,7.2)-Pos(-3.3,0,7.6)*Box(4,8,2))-cyl(.79,20,-5),group="shank"); put("frame_seal",Pos(-31,37.,487)*Rot(-90,0,0))
wire("thigh_tube","Silicone tube on the thigh cable where it passes the pyramid's plug","silicone",Path([(0,0,z) for z in(564.5,567.,570.,573.4)]),3.2,2.3,group="thigh"); LG[0]="shank"
# --- ankle: joint sensor and load cell, down behind the boards along the right frame
cable("ankle_angle","Ankle joint sensor cable",P("v6a","main_ankle_angle",1),plug("a6",S["a6"]),[(16.8,-16.5,255),(15,-19,249),(10,-24,243),(4,-28.5,234),(2,-29,218),(-6,-26.5,198),(-15,-25,180),(-18,-24.5,163),(-13,-23.,146),(-4,-21,130),(0,-19.6,120)],d=.8,moves=("shank","shank"),tails=(24,0))
cable("load_cell","Load cell cable, loop beside the ankle",P("v4a","main_load_cell",1),plug("lc",S["lc"],(1,2,3,4)),[(16.8,.4,263),(16.6,0,255),(15,-3,249),(13,-14,243.5),(10,-24,240),(4.5,-28,228),(3,-28,216),(-6,-23,198),(-15,-20.5,180),(-18,-19.5,163),(-17,-20.5,146),(-17,-22.5,126),(-20,-24,114),(-26,-24.5,110.5)],d=.6,cols=("cable_orange","cable_black","cable_blue","cable_white"),moves=("shank","arod"),slack=4.,tails=(38,0))
# --- stages: every lead is a tail soldered on the bench; it leaves its hole upwards over the board's top edge
DP,DA=2.0,1.8                                                                  # 0.75 mm2 in 0.45 of silicone (knee, at most 117 C), 0.5 mm2 (ankle, at most 103 C), v2/loom_heat.py (motors in star)
PH=("cable_blue","cable_yellow","cable_green") if "cable_yellow" in MATS and "cable_green" in MATS else ("cable_blue","cable_white","cable_black")
def hole(name,d,dz=0.): q=PORTS[name]; return (A3(*q["at"])+A3(-d/2-.1,0,dz),A3(0,0,1))
# ankle motor: from the plug down into the pocket behind the ankle stage and up again to the pads. pads from the left: A, B, C
m=sorted(plug("am3",S["am3"]),key=lambda e:e[0][1])                  # from the right
for c,q,v,sl in(("C",2,[(15,-22.5,222),(13.5,-24.5,206),(7,-24,192),(9,-19.5,190),(13.5,-19.8,205),(15.5,-19.5,217),(16.2,-13,219)],4.),("B",1,[(15.5,-24,221),(12.5,-24.5,202),(9,-20,187),(10,-13.5,187),(12.8,-13.2,205),(15.8,-12,217.5),(16.3,-4,219.5)],2.),("A",0,[(15.5,-26,220),(11,-26.3,205),(6,-21,184),(8.5,-11,186),(12.6,-10.6,205),(15.8,-9,219),(16.3,5,221.5)],2.)):
    cable("ankle_phase_%d"%(1+"ABC".index(c)),"Ankle motor lead "+c,[m[q]],[hole("ankle_phase_"+c,DA)],v,d=DA,cols=(PH["ABC".index(c)],),moves=("abody","shank"),slack=sl)
# knee motor: round the tray's right side above the wall, down through the foam into the 3-pole joint between ankle drive and wall; from there up the left channel to the pads
a,b=joint("j3",(12.2,-3.5,244.2),(0,1,0),(1,0,0)); m=sorted(plug("m3",S["m3"]),key=lambda e:-e[0][2]); a=sorted(a,key=lambda e:e[0][0]); b=sorted(b,key=lambda e:e[0][0])
for i,(c,h) in enumerate(zip("ABC",(274,270,266))):
    cable("knee_lead_%d"%(1+i),"Knee motor lead "+c+", drive to joint",[m[i]],[a[i]],[(-11-i,-29.5-i,315),(-10-i,-33.4-.8*i,(335,333,330)[i]),(-1,-35.4-.5*i,(342.6,340.3,338)[i]),((13.4,11.1,8.8)[i],-33.1,(333,331.5,330)[i]),((13.2,11,8.8)[i],-33.1,322),((9,6.8,5)[i],(-34.6,-33.4,-35.8)[i],310),((2.3,-35.5,290),(0,-33.4,290),(0,-36.3,290))[i],((3.5,-35.,280),(2.5,-33.6,279),(2.5,-36.4,278))[i],(11.2,(-30.5,-31.6,-30.5)[i],h-3),((13.6,-23.6,256),(13.4,-26,257),(14.,-28,258))[i],(10.2+1.9*i,(-19,-20.5,-22)[i],249)],d=DP,cols=(PH[i],),moves=("kbody","shank"),slack=2.,bend=13.8)
    cable("knee_phase_%d"%(1+"ABC".index(c)),"Knee stage tail, phase "+c,[b[i]],[hole("knee_phase_"+c,DP)],[(13+1.5*i,14,244.5),(14+i,22.5,247),(14.5,(25.5,23.6,26.6)[i],256),(15,(25.5,23.6,26.6)[i],268),(18,(20,17,14)[i],(274.8,277,279)[i]),(20,(14,4,-6)[i],(275,277.2,279)[i])],d=DP,cols=(PH[i],),slack=2.)
# battery: from the barrels of the pack's socket round the tray's left side, down into the 2-pole joint; each contact on the stages' side holds two wires, one to each stage
a,b=joint("j2",(2.6,3.5,244.2),(0,-1,0),(1,0,0)); a=sorted(a,key=lambda e:e[0][0]); b=sorted(b,key=lambda e:e[0][0])
for i,(nm,q,h) in enumerate((("plus","+",263),("minus","-",268))):
    col="cable_red" if i==0 else "cable_black"; p0=np.array(PORTS["pack_"+nm]["at"])
    cable("pack_"+nm,"Battery lead "+q,[(p0,A3(0,0,-1))],[a[i]],[(.5,p0[1]+3,274),(2,31,h),(8,32.6,h-2),(13,30,h-5),(13.5-i,24.5,256),(12.5-2*i,21.5,248),(6-2*i,17,244.3)],d=2.5,cols=(col,),slack=2.)
    P_=b[i][0]; o=A3(0,0,1.02)
    cable(f"knee_power_{nm}",f"Knee stage tail, battery {q}",[(P_+o,b[i][1])],[hole("knee_power_"+nm,DP)],[(5+3*i,-14,245.5),(13,-17.5-2*i,246),(16.5,-20-2.2*i,253),(16.6,-20.5-2.2*i,263),(18,-19+2*i,274.5+3*i),(20,-9+9*i,275.6+2.3*i)],d=DP,cols=(col,))
    cable(f"ankle_power_{nm}",f"Ankle stage tail, battery {q}",[(P_-o,b[i][1])],[hole("ankle_power_"+nm,DP)],[(6+3*i,-13,243.4),(13,-17,240),(15,-18+3*i,232),(17,-15.5+3*i,224),(16.6,-10+9*i,220+3.5*i)],d=DP,cols=(col,))
# sensors of the two motors
def holes_(name,n):
    """the header's holes from behind: two rows of four, 1.27 apart; the thin wires leave towards the middle, flat along the board"""
    q=A3(*PORTS[name]["at"]); return [(q+A3(-.55-.85*(k//4),-1.2,((k%4)-1.5)*1.27),A3(0,-1,0)) for k in range(n)]
TEMP=dict(ankle=A3(*PORTS["ankle_winding"]["at"])+A3(-.55,-1.,0),knee=A3(*PORTS["knee_winding"]["at"])+A3(-.55,-1.,0))
A_=order(plug("e7a",S["e6"]),"adrive","enc_conn_pin")
cable("ankle_enc","Ankle motor sensor cable",A_[1:],holes_("ankle_motor_sensor",6),[(7.6,-20.5,243.5),(10,-14,243.),(14,2,241.5),(14.2,12,239.5),(14,16.5,230),(13.2,17,218),(13.4,15.8,209)],d=.8,cols=C7[1:],moves=("abody","shank"),brk=24.,fade=22.,slack=6.)
cable("ankle_winding","Ankle motor winding sensor lead",[A_[0]],[(TEMP["ankle"],A3(0,-1,0))],[(7.6,-20.5,243.5),(10,-14,243.),(13.6,2,243),(13.6,13,241),(13.2,18.5,230),(12,19,218),(10.5,18,205),(10.5,17.5,190),(12.5,14.5,178)],d=.8,cols=C7[:1],moves=("abody","shank"),slack=6.)
a,b=joint("j8",(14.2,0.,256.),(0,1,0),(0,0,1)); a,b=a[:7],b[:7]
cable("knee_enc","Knee motor sensor cable, drive to joint",order(plug("e7",S["e4"]),"kdrive","encoder_contact"),a,[(-11.5,-32.5,262.9),(-8,-34.6,260.5),(-3,-34.4,258),(3,-34.2,259.5),(8,-32.4,261.5),(12.4,-29.5,261.5),(13.9,-23,258),(13.9,-15,256)],d=.8,cols=C7,brk=24.,fade=22.,moves=("kbody","shank"),slack=9.)
cable("knee_sens","Knee stage tail, motor sensor",b[1:],holes_("knee_motor_sensor",6),[(14.2,9.5,256.5),(14.8,14,259),(16.6,16.5,263.5)],d=.8,cols=C7[1:],brk=14.,fade=13.,slack=7.)
cable("knee_winding","Knee stage tail, winding sensor",[b[0]],[(TEMP["knee"],A3(0,-1,0))],[(14.6,9,251),(16,12.5,242),(18,15,235.5)],d=.8,cols=C7[:1],slack=2.)
# CAN: both pairs end in one plug at the main board
def can(name): q=A3(*PORTS[name]["at"]); return [(q+A3(-.55,.9,z),A3(0,1,0)) for z in(-2.,0.)]
CY=("cable_yellow" if "cable_yellow" in MATS else "cable_white","cable_black")
c=P("v4a","main_drives_can",1); cable("knee_can","CAN to the knee stage",c[:2],can("knee_can"),[(16.8,13,255),(15.2,15.5,247),(15.2,18.5,237),(14.6,17.5,227),(15.4,10,223.5),(16.4,0,224),(16.8,-10,226),(16.8,-18.5,231),(17.4,-19,238)],cols=CY)      # its own two wires, not a branch of the ankle's: one break silences one stage only. The loop is what follows the plate 45 mm out
cable("ankle_can","CAN to the ankle stage",c[2:],can("ankle_can"),[(16.8,15,255),(15,17,248),(15.5,20,238),(15,23,226),(13.5,24,208),(12,20,190),(13,5,181),(15.5,-8,180.5)],cols=CY)
b=P("vp2a","node_supply")
for i,(nm,q,ang) in enumerate((("plus","+",0),("minus","-",50))):
    v,h=zip(*intrunk(2.3,ang)); p0=PORTS["pack_"+nm]["at"]; e=min(range(2),key=lambda j:(b[j][0][2]<445.7)!=(i==1))
    cable("node_supply_"+nm,"Knee node, battery "+q,[(A3(p0[0]-2.1,p0[1],p0[2]),A3(0,0,-1))],[b[e]],[(1,p0[1]+1,268),(3,p0[1]-4,255),(3,0,253.2),(2.5,-20,253.2),(3,-31.5,257),(-1,-35.5,272),*v[::3],(6,-37.2,433),(14,-35.8,439)],d=1.4,cols=("cable_red" if i==0 else "cable_black",),hold=list(zip(v,h))[::3],tails=(0,46))
# ================================================================ brake release: wire, sheath, adjuster, and the lever in the left frame's slot
YO=L.width_at(2,451.5); XC=-1.6; YP,ZP=YO-5.,439.5; NP=(XC,YP-6.6,ZP-2.4)     # frame's outer face; the wire's line; the lever's pin; the nipple in the lever at rest
ZS=(429.9,471.6); XS=(-3.2,2.6)                                                         # the frame's two M2 holes
LAND=[(z0,z1,min(inner(x_+x,z) for x in(-2.8,0.,2.8) for z in(z0+.2,(z0+z1)/2,z1-.2))-.05) for x_,z0,z1 in((-3.2,427.4,432.6),(2.6,470.,473.8))]; print("lever housing, lands on the frame (z, z, y):",[tuple(round(q,2) for q in l) for l in LAND])
def lever_base():
    """body in the slot, one land with a screw below and one above; clear of the knee boss and the arch's foot in front (x under 6.4 above z 464, all under z 474)"""
    y0=min(l[2] for l in LAND)-2; b=Pos(2,(y0+YO-.35)/2,451.5)*Box(13.5,YO-.35-y0,35.5)
    b=b&(Pos(2,y0-1,451.5)*Rot(-90,0,0)*extrude(RectangleRounded(13.5,35.5,2.9),30))      # corners as round as the slot
    for (z0,z1,y),e,x_ in zip(LAND,(434.6,468.6),XS): a,c=min(z0,e),max(z1,e); b+=Pos(x_,y-1,(a+c)/2)*Box(5.6,2,c-a)
    b-=Pos(2,YO-4,448.7)*Box(10.9,40,30.3)+Pos(15.8,YO,474)*Box(20,60,20)
    b-=Pos(XC+.2,YP-7,ZP-6)*Box(4.6,14,13)+Pos(0,YP,ZP)*Rot(0,90,0)*Cylinder(1.02,40); return b-[Pos(x_,40,z)*Rot(90,0,0)*Cylinder(1.1,30) for x_,z in zip(XS,ZS)]
def lever():
    p=extrude(Plane.YZ*Pos(0,0)*make_face(Polyline((YP-2.6,ZP-2.6),(YP+2.6,ZP-2.6),(YO-1.,ZP+2),(YO-1.2,ZP+20.4),(YO-4.2,ZP+22.2),(YO-4.6,ZP+18.4),(YP-2.6,ZP+2.6),close=True)),10.4,both=False); p=Pos(-3.2,0,0)*p
    a=Pos(XC,YP-4.6,ZP-1.2)*Rot(20,0,0)*Box(3.2,9.4,4.2); s=p+a-Pos(0,YP,ZP)*Rot(0,90,0)*Cylinder(1.05,40)-Pos(NP[0]-1.4,NP[1],NP[2])*Rot(0,90,0)*Cylinder(1.65,5.2)-Pos(NP[0],NP[1],NP[2]-4)*Box(1.4,1.4,8)
    return s-Pos(2,YO-3,ZP+17.4)*Box(8.5,9,1.2)      # slit for the pull loop
def loop():
    """webbing 8 x 0.8: through the slit, round the lever's tip, both layers down over its face, sewn together at the lower end"""
    q=lambda y0,y1,z0,z1:Pos(2,YO+(y0+y1)/2,ZP+(z0+z1)/2)*Box(8,y1-y0,z1-z0)
    return q(-.95,-.15,-2.5,17.8)+q(-5.6,-.15,17.,17.8)+q(-5.6,-4.8,17.,23.5)+q(-5.6,.7,22.7,23.5)+q(-.15,.7,-2.5,23.5)
part("lever_loop","Brake release: pull loop of webbing, sewn","fabric",loop); put("lever_loop",Location())
part("lever_base","Brake release: lever housing, goes into the frame's slot from inside","al_black",lever_base); part("lever","Brake release: lever","paint_orange",lever); put("lever_base",Location()); put("lever",Location())
part("lever_pin","Brake release: lever pin d 2 x 13.4","steel_ground",lambda:chamf(cyl(1.,13.4),.2)); put("lever_pin",Pos(2-6.7,YP,ZP)*Rot(0,90,0)); part("lever_screw","Button screw M2 x 5, lever housing to frame","steel_black",screw,2,5,"button"); put("lever_screw",*[Pos(x_,l[2]-2,z)*Rot(90,0,0) for x_,z,l in zip(XS,ZS,LAND)])
HP,HN=ex(min(inserts(1),key=lambda q:abs(q.position.Z-422))); HN=HN if HN[1]<0 else -HN; ZA=419.; HP=HP+HN*.16
def slope(x0,y0,a1,a2,z):
    """what lies beyond the frame's raised inner face, which slopes: two planes that meet at x0, y0 with the falls a1 and a2 per mm"""
    return Pos(0,0,z-20)*extrude(make_face(Polyline((x0-30,y0+30*a1),(x0,y0),(x0+30,y0-30*a2),(x0+30,90),(x0-30,90),close=True)),40)
def bracket():
    f=on_axis(tuple(HP),tuple(HN),(0,0,1))*box(8,8,2.,1.); q=A3(XC,NP[1],ZA); r=HP+HN*1.; m=(q+r)/2; d=q-r; b=f+Pos(*q)*cyl(4.,6,-3)+Location(Plane(origin=tuple(m),x_dir=tuple(U(d)),z_dir=tuple(U(np.cross(d,(0,0,1))))))*Box(np.linalg.norm(d)-2,5.,2.4)
    b-=Pos(*q)*cyl(5.2,8,3.)+Pos(16.8,41,427.5)*Box(10,8,10)+slope(9.,42.1,.25,.42,422); return b-Pos(*q)*cyl(2.52,20,-10)-on_axis(tuple(HP),tuple(HN),(0,0,1))*cyl(1.35,20,-10)-on_axis(tuple(HP+HN*2),tuple(HN),(0,0,1))*cyl(2.6,8)
part("adjuster_bracket","Brake release: bracket of the cable adjuster","al_black",bracket); put("adjuster_bracket",Location())
qb=on_axis(tuple(HP+HN*2),tuple(HN),(0,0,1)); part("bracket_screw_m2_5","Button screw M2.5 x 7, adjuster bracket","steel_black",screw,2.5,7,"button"); put("bracket_screw_m2_5",qb)
def adjuster():
    p=[(.8,6),(2.5,6)]; z=6.
    while z>-7: p+=[(2.5,z-.1),(2.1,z-.4),(2.5,z-.7)]; z-=.8
    return turned(p+[(2.5,-7.4),(3.4,-7.4),(3.4,-11.),(1.65,-11.),(1.65,-4.),(.8,-4.)])-[Rot(0,0,30*i)*Pos(3.5,0,-9.2)*Cylinder(.35,4) for i in range(12)]
part("adjuster","Brake release: cable adjuster M5 x 0.8, knurled","al_milled",adjuster); put("adjuster",Pos(XC,NP[1],ZA)); part("adjuster_nut","Brake release: lock nut M5, thin","steel",lambda:extrude(RegularPolygon(8/sqrt(3),6),2.7)-cyl(2.52,9,-3)); put("adjuster_nut",Pos(XC,NP[1],ZA+3.02))
part("wire_nipple","Brake release: end nipple, pressed on the wire","brass",lambda:Rot(0,90,0)*(cyl(1.6,2.3,-1.15))-cyl(.56,9,-4.5)); put("wire_nipple",Pos(*NP))
RL=lambda *p:tuple((KD_*Pos(*p)).position); rd=lambda p,q:U(A3(*RL(*q))-A3(*RL(*p)))
part("wire_nipple_low","Brake release: end nipple at the drive","brass",lambda:cyl(1.2,2.6)-cyl(.56,9,-3)); RC=28.75; a0=RL(-7.6,RC,-31.2); dl=rd((0,RC,-31.2),(1,RC,-31.2)); put("wire_nipple_low",on_axis(a0,tuple(dl))); LIB["wire_nipple_low"]=(*LIB["wire_nipple_low"][:2],"kbody",*LIB["wire_nipple_low"][3:])  # it sits in the drive's release pin and swings with it
# the port looks straight at the calf shell: a bent guide tube turns the wire up before the bendy sheath begins (as on bicycle brakes). It sits in the drive's stop and swings with it
w_=U(A3(.5,0,1.)); t_=np.radians(np.linspace(0,65,24))[:,None]; GT=A3(*RL(14.55,RC,-31.2))+12.*(np.sin(t_)*A3(*dl)+(1-np.cos(t_))*w_); gd=U(np.cos(t_[-1])*A3(*dl)+np.sin(t_[-1])*w_)
wire("release_tube","Brake release: bent guide tube","steel",Path([tuple(q) for q in GT],tuple(dl),tuple(gd)),3.,1.4,group="kbody")
sa=[(GT[-1],gd)]; sb=[(A3(XC,NP[1],ZA-4.05),A3(0,0,-1))]; SC={z:(l_,c_,-u_) for z in(373.,) for l_,c_,u_ in[on_insert('small',1,z,True)]}; n=lambda z:tuple(SC[z][1])
e=cable("release_sheath","Brake release: outer sheath",sa,sb,[(-50,33,308),(-28,39.5,335),(-8,41.5,358),n(373.),(XC,NP[1],ZA-13)],d=3.,cols=("cable_black",),hold=[*[(n(z),SC[z][2]) for z in SC],((XC,NP[1],ZA-12),A3(0,0,1))],moves=("kbody","shank"),slack=3.,bend=19.)
P0=e.Q; [(LIB.pop(q),PL.pop(q)) for q in("release_sheath","release_sheath_end_1")]
def two(id,nm,mat,e,l,d,di=0.):
    """a wire whose first l mm swing with the knee drive: two pieces, in the leg one wire"""
    wire(id,nm,mat,e.part(l/e.L,1),d,di); wire(id+"_end_1",nm+", lowest part, swings with the drive",mat,e.part(0,l/e.L),d,di,group="kbody")
two("release_sheath","Brake release: outer sheath","cable_black",e,END,3.,1.4)
two("release_wire","Brake release: inner wire, stranded, d 1.1","braid_steel",Path([tuple(a0),*[tuple(q) for q in GT[:-1:6]],*[tuple(q) for q in P0[:-6:12]],tuple(P0[-1]),(XC,NP[1],ZA+8),NP],dl,(0,0,1)),22.15+12*np.radians(65)+END,1.1)
for z in(373.,): clip("small",1,z,True)
def foot_small(pos,ori): return pclip(1.6,3.1,6.,10.4,7.4)-Location(pos,ori).inverse()*slope(8.,41.85,.26,.4,373)
_l=PL["pclip_small"][0]; part("pclip_small","Cable clip, small","steel",foot_small,tuple(_l.position),tuple(_l.orientation))
# ================================================================ everything goes in
for id,at in PL.items():
    name,mat,group,(V_,N_,F__,ns,vol,ok)=LIB[id]; assert mat in MATS,mat
    K.P[id]=dict(id=id,name=name,mat=mat,group=group,why="",T=[mat34(q) for q in at],solids=ns,vol_mm3=vol); K.P[id]["_"]=(V_,N_,F__)
if __name__=="__main__":
    K.done(); json.dump(dict(cables=[dict(id=i,thick=od,wire=d,n=n,loose=brk,moves=mv,held=hd,path=np.round(P,3).tolist()) for (i,P,_),(j,od,d,n,brk,mv,hd) in zip(LAID,TAB)],open=OPEN),open(os.path.join(HERE,"loom_ways.json"),"w"))
    print("bends (bundle, least allowed | single wire, least allowed | length):"); [print("  ","TIGHT" if b[1]<b[2] or b[3]<b[4] else "ok   ",*b) for b in BEND]; [print("   tightest wires",k,v) for k,v in WH.items() if k in[b[0] for b in BEND if b[3]<b[4]]]; print("clips:",CLIPS); print("NOT DRAWN:",OPEN)
    import sizes; sizes.check("loom")
