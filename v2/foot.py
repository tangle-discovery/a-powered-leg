"""FOOT: a low carbon foot, left side (the brake's release lever sits in the left frame and must be outside). Two blades and a rubber heel spring, open to the eye, on its own trail sole. Big toe towards -y; the outlines are written for a right foot and mirrored by HAND, writing and clamp are not. Sizes are assumed unless order/foot.json says otherwise; nothing here is built or tested.
From the top: ankle block | top blade, z 62 to 54 under the block, down over the instep to the ball | aluminium clamp plate. The foot blade runs from heel to toes and hangs on the top blade by two M8 bolts at the ball; a rubber spring stands between its heel and the clamp plate.
The choice: worn bare. The sole is glued to the blades like the sole of a climbing shoe and is replaced when it is worn, so there is no foot shell to hide the carbon. The blade is 253 long and 83 wide. Whether it goes into a foot shell or a shoe once the sole is off has not been checked.
The cowl carries the leg's own outline past the clamp; its rim runs 1.2 mm under the ears of the frame through the whole turn, and front and back have a groove outside, 2.3 high and 1.5 deep, for the bead of the ankle boot.
Plies, soles and cowl are exact triangle solids (manifold), drawn flat and set on their curve; screws and nuts come from kit."""
from kit import *
import manifold3d as m3
from scipy.interpolate import PchipInterpolator,splprep,splev
K=Kit("foot"); M=m3.Manifold; CS=m3.CrossSection; T0=time.time(); say=lambda *a:print(f"{time.time()-T0:5.0f}s",*a,flush=True); C_=np.array; RND=m3.JoinType.Round
HAND=-1                                                                    # 1 right, -1 left: turns over the plan of blades and sole
BOLTS=[(-30,19),(-30,-19),(21,19),(21,-19)]; DOW=[(0,19),(0,-19)]          # the same in v2/ankle.py, which owns the screws and the dowels
ZF,ZB,ZP=62.,54.,46.5                                                      # clamp face, under the top blade, under the clamp plate
# ------------------------------------------------ triangle-solid tools
def normals(V,F,ang=32.):
    """corner normals: faces round a vertex are averaged only where they meet at less than ang"""
    P=V[F]; n=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]); a=np.linalg.norm(n,axis=1); u=n/np.maximum(a,1e-12)[:,None]; c=F.reshape(-1); f=np.repeat(np.arange(len(F)),3); o=np.argsort(c,kind="stable"); c,f=c[o],f[o]; st=np.searchsorted(c,np.arange(len(V)+1)); N=np.zeros((len(c),3)); k=np.diff(st)
    for d in np.unique(k):
        if d==0: continue
        v=np.where(k==d)[0]; idx=st[v][:,None]+np.arange(d); g=f[idx]; U=u[g]; W=n[g]; w=np.einsum("vik,vjk->vij",U,U)>cos(radians(ang)); N[idx]=np.einsum("vij,vjk->vik",w.astype(float),W)
    N/=np.maximum(np.linalg.norm(N,axis=1),1e-12)[:,None]; out=np.zeros_like(N); out[o]=N; VV=V[F].reshape(-1,3); q,i=np.unique(np.round(np.hstack([VV,out*20]),3),axis=0,return_inverse=True); i=i.reshape(-1,3); r=np.zeros((len(q),6)); r[i.reshape(-1)]=np.hstack([VV,out]); return r[:,:3].astype("f4"),r[:,3:].astype("f4"),i.astype("i4")
def snap(q):
    """corners to hundredths, doubles welded: no slivers that fall open when the mesh is packed"""
    g=q.to_mesh(); U,i=np.unique(np.round(np.asarray(g.vert_properties)[:,:3].astype(float),2),axis=0,return_inverse=True); f=i.reshape(-1)[np.asarray(g.tri_verts).astype(int)]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
    r=M(m3.Mesh(U.astype("f4"),f.astype("u4"))); return r if r.status()==m3.Error.NoError and abs(r.volume()/q.volume()-1)<.001 else q
def madd(id,name,mat,q,at=None,ang=32.):
    ms=[s for s in (q if isinstance(q,(list,tuple)) else [q]) if s.volume()>1e-6]
    if not ms: K.bad.append(id+": empty"); return
    A=[];n=0
    for s in ms: g=s.to_mesh(); v,w,f=normals(np.asarray(g.vert_properties)[:,:3].astype(float),np.asarray(g.tri_verts).astype(int),ang); A.append((v,w,f+n)); n+=len(v)
    at=[Pos()] if at is None else ([at] if isinstance(at,Location) else list(at)); assert mat in MATS and id not in K.P,id
    K.P[id]=dict(id=id,name=name,mat=mat,group="foot",why="",T=[mat34(p) for p in at],solids=sum(len(s.decompose()) for s in ms),vol_mm3=round(sum(s.volume() for s in ms),2),_=tuple(np.concatenate([a[i] for a in A]) for i in range(3)))
def add(id,name,mat,s,at=None,**k): K.add(id,name,mat,s,at,group="foot",**k)
def man(s,tol=.03):
    V,N,F=mesh(s,tol,.25); U,i=np.unique(np.round(V,4),axis=0,return_inverse=True); f=i.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; q=m3.Mesh(U.astype("f4"),f.astype("u4")); q.merge(); return M(q)
def mv(q,loc): return q.transform(C_(mat34(loc)).reshape(3,4))
def ccw(q): q=np.asarray(q,float); return q if (q[:,0]*np.roll(q[:,1],-1)-np.roll(q[:,0],-1)*q[:,1]).sum()>0 else q[::-1]
def cs(*p): return CS([ccw(q) for q in p])
def rings(c,lev):
    """a solid between outlines: lev=[(z,inset),..] going up, the same outline pushed inwards by inset. Bevels, drafts, bulges"""
    P=[np.asarray(p,float) for p in (c.to_polygons() if isinstance(c,CS) else c)]; Q=[]; NN=[]
    for p in P:
        d=np.roll(p,-1,0)-p; d/=np.maximum(np.linalg.norm(d,axis=1),1e-9)[:,None]; e=np.c_[d[:,1],-d[:,0]]; b=np.roll(e,1,0); s=(e+b)/np.maximum(1+(e*b).sum(1),.35)[:,None]; Q.append(p); NN.append(s)
    t=np.asarray(m3.triangulate(P)); q=np.concatenate(Q); nn=np.concatenate(NN); n=len(q); V=np.concatenate([np.c_[q-nn*o,np.full(n,z)] for z,o in lev]); F=[t[:,::-1],t+n*(len(lev)-1)]; s=0
    for p in P: k=len(p); a=np.arange(k)+s; b=(np.arange(k)+1)%k+s; F+=[x for j in range(len(lev)-1) for x in(np.c_[a+j*n,b+j*n,b+j*n+n],np.c_[a+j*n,b+j*n+n,a+j*n+n])]; s+=k
    r=M(m3.Mesh(V.astype("f4"),np.concatenate(F).astype("u4")))
    if r.status()!=m3.Error.NoError: K.bad.append(f"rings {r.status()}")
    return r
def bev(c,z0,z1,a=.4,b=None): b=a if b is None else b; return rings(c,([(z0,a),(z0+a,0)] if a else [(z0,0)])+([(z1-b,0),(z1,b)] if b else [(z1,0)]))
def rr(x,y,w,h,r=1.,a=0): return CS.square((w-2*r,h-2*r),True).offset(r,m3.JoinType.Round,2,24).rotate(a).translate((x,y))
def ci(x,y,r,n=28): return CS.circle(r,n).translate((x,y))
def rod(x,y,r,z0,z1,n=28): return M.cylinder(z1-z0,r,r,n).translate((x,y,z0))
def bend(q,f,l=5.): return q.refine_to_length(l).warp_batch(lambda v:np.c_[v[:,0],v[:,1],v[:,2]+f(v[:,0])])     # z becomes height above the curve f(x)
def between(c,f,g,l=3.):
    """a solid over plan c between the curves f(x) and g(x): cut into strips across the foot, so it needs few triangles"""
    a,_,b,_=c.bounds(); X=np.arange(floor(a/l),ceil(b/l)+1)*l;      # stations at whole multiples of l: neighbours share them, so stacked layers meet without biting
    V=[];T=[];k=0
    for x0,x1 in zip(X[:-1],X[1:]):
        P=(c^CS.square((x1-x0,400)).translate((x0,-200))).to_polygons()
        if len(P): t=np.asarray(m3.triangulate(P)); v=np.concatenate(P); V.append(v); T.append(t+k); k+=len(v)
    V=np.concatenate(V); T=np.concatenate(T); r,i=np.unique(np.round(V,4),axis=0,return_inverse=True); T=i.reshape(-1)[T]; T=T[(T[:,0]!=T[:,1])&(T[:,1]!=T[:,2])&(T[:,0]!=T[:,2])]; n=len(r)
    E=np.concatenate([T[:,[0,1]],T[:,[1,2]],T[:,[2,0]]]); h=E[:,0].astype(np.int64)*n+E[:,1]; e=E[~np.isin(h,E[:,1].astype(np.int64)*n+E[:,0])]; q=m3.Mesh(np.concatenate([np.c_[r,f(r[:,0])],np.c_[r,g(r[:,0])]]).astype("f4"),np.concatenate([T[:,::-1],T+n,np.c_[e,e[:,1]+n],np.c_[e[:,0],e[:,1]+n,e[:,0]+n]]).astype("u4")); s=M(q)
    if s.status()!=m3.Error.NoError: K.bad.append(f"between {s.status()}")
    return s
def band(c,x0,x1,y0=-99,y1=99): return c^CS.square((x1-x0,y1-y0)).translate((x0,y0))
u=lambda q:CS.batch_boolean(q,m3.OpType.Add); U=lambda q:M.batch_boolean(q,m3.OpType.Add); flat=lambda v:(lambda x:np.full_like(np.asarray(x,float),v))
def text(s,size,h=.6):
    b=max(size,2.6); k=size/b
    try: return man(extrude(Text(s,b,font_path=FONT),h)).scale((k,k,1.))
    except Exception: K.bad.append("text not cut: "+s); return M()
# ------------------------------------------------ the side view
def path(x,z,segs,step=1.):
    a=0.; R=[(x,z,a)]
    for g in segs:
        if g[0]=="l": n=max(1,round(g[1]/step)); r=[(g[1]/n,0.)]*n
        else: b=radians(g[2])-a; l=abs(b)*g[1]; n=max(2,round(l/step)); r=[(l/n,b/n)]*n
        for d,b in r: m=a+b/2; x+=d*cos(m); z+=d*sin(m); a+=b; R.append((x,z,a))
    return C_(R)
pch=lambda *p:(lambda f:lambda x:f(np.asarray(x,float)))(PchipInterpolator([q[0] for q in p],[q[1] for q in p],extrapolate=True))
FT=pch((-75,3.6),(-46,4.6),(-10,4.6),(12,5.2),(120,5.2),(150,4.2),(190,2.8))          # thickness of the foot blade
_w=pch((-75,9),(-12,9),(0,9.8),(32,15.5),(66,10.2),(84,9),(200,9))
def fb(x): x=np.asarray(x,float); return _w(x)+np.where(x>124,175-np.sqrt(np.maximum(1,175**2-(x-124)**2)),0)+np.where(x<-42,58-np.sqrt(58**2-(np.minimum(x,-42)+42)**2),0)       # its under side
fT=lambda x:fb(x)+FT(x)
LIN=.5; ZC=float(fT(113))+LIN; TT=pch((-60,8),(40,8),(102,5.6),(140,5.6)); R1,R2,AN=32.,38.,48.; _d=58-(ZC+float(TT(113))/2); _l=(_d-(R1+R2)*(1-cos(radians(AN))))/sin(radians(AN))
TP=path(-44,58,[("l",80),("a",R1,-AN),("l",_l),("a",R2,0),("l",40)]); X1=float(TP[-1,0]-40)
def fn(P,t,f): c=np.c_[P[:,0]-np.sin(P[:,2])*t(P[:,0])*f,P[:,1]+np.cos(P[:,2])*t(P[:,0])*f]; c=c[np.argsort(c[:,0])]; return lambda x:np.interp(x,c[:,0],c[:,1])
tb,tT=fn(TP,TT,-.5),fn(TP,TT,.5); print("top blade lies flat from x",round(X1,1),"z",round(ZC,2))
def B(x): x=np.asarray(x,float); return np.where(x>118,156-np.sqrt(np.maximum(1,156**2-(x-118)**2)),0)+np.where(x<-46,52-np.sqrt(52**2-(np.minimum(x,-46)+46)**2),0)              # the ground line of the sole: rolls up at heel and toe
onf=lambda f,x,y,d=0.:Pos(x,y,float(f(x)))*Rot(0,-degrees(atan(float(f(x+.4)-f(x-.4))/.8)),0)*Pos(0,0,d)
# ------------------------------------------------ the foot from above
_o=C_([(-68,0),(-65.5,11),(-57,20.5),(-42,25.5),(-20,26.5),(10,25),(38,25.5),(66,30.5),(94,37),(118,40.5),(142,40),(162,36.5),(176,29.5),(184,19),(184,11),(179.5,2),(173,-8),(163,-19),(149,-29),(130,-36.5),(108,-41),(84,-41.5),(56,-37.5),(26,-32),(-6,-28),(-34,-25.5),(-54,-20.5),(-64.5,-11.5)],float)
_o[:,1]*=HAND; _c=splprep(np.r_[_o,_o[:1]].T,s=6,per=1)[0]; Q=ccw(C_(splev(np.linspace(0,1,281)[:-1],_c)).T); Q[:,0]=(Q[:,0]-Q[:,0].min())*253/np.ptp(Q[:,0])-68; OUT_=cs(Q)
XR,YR=134.,7.*HAND; TIP=(200.,11.5*HAND)                                             # the split between big toe and the others: from its round end to beyond the toes
def slit(w,r): d=C_(TIP)-(XR,YR); n=C_((-d[1],d[0]))/np.hypot(*d); return cs([tuple(C_((XR,YR))+n*w/2),tuple(C_((XR,YR))-n*w/2),tuple(C_(TIP)-n*(w/2+.9)),tuple(C_(TIP)+n*(w/2+.9))])+ci(XR,YR,r,40)
def soften(c,r): return c.offset(-r,RND,2,64).offset(r,RND,2,64)
foot2=OUT_-slit(3.6,3.2); foot2=soften(foot2,5.5)+band(foot2,-99,150)
def plies(plan,f,g,t,n,R=1.1,l=1.5):
    """real layers: the outer ones step back so that the cut edge comes out round, every second one a hair more, as a cutter leaves it"""
    A=[[],[]]
    for j in range(n):
        d=min(j+.5,n-j-.5)*t/n; o=(R-sqrt(R*R-(R-d)**2) if d<R else 0.)+(.08 if j%2 else 0.); a,b=j/n,(j+1)/n; c=plan.offset(-o,RND,2,48) if o else plan; c=c.simplify(.02); c=CS([q[abs(q[:,0]-np.round(q[:,0]/l)*l)>.03] for q in c.to_polygons()])      # corners a hair beside a station would leave slivers
        A[j%2].append(between(c,lambda x:f(x)*(1-a)+g(x)*a,lambda x:f(x)*(1-b)+g(x)*b,l))
    return A
BALL=[(113,17.*HAND),(113,-19.*HAND)]; HOLD=[(-6,0),(24,0)]; XS=-28.                 # ball bolts, holding screws, heel spring
top2=[(-43,-19),(-36,-26),(20,-26),(44,-25.6),(62,-26.5),(84,-31),(104,-34.5),(118,-34),(126,-27),(128.5,-12),(129.5,4),(129,17),(125,27.5),(116,32),(102,31),(84,28.5),(62,25.6),(44,25.3),(20,26),(-36,26),(-43,19)]
top2=soften(cs([(x,y*HAND) for x,y in top2]),6.).offset(8,RND,2,64).offset(-8,RND,2,64)
a,b=plies(top2-u([ci(x,y,4.55) for x,y in BOLTS]+[ci(x,y,2.56) for x,y in DOW]+[ci(x,y,2.2) for x,y in HOLD]+[ci(x,y,4.1) for x,y in BALL]),tb,tT,8.,25)
csk=U([M.cylinder(2.4,2.1,4.5,32).translate((x,y,ZF-2.4)) for x,y in HOLD]+[M.cylinder(1,4.5,4.5,32).translate((x,y,ZF)) for x,y in HOLD]); a,b=[[p-csk for p in q] for q in(a,b)]
pocket=U([M.cylinder(4,8.55,8.55,64).translate((x,y,float(tT(x))-1.2)) for x,y in BALL]); a,b=[[q-pocket for q in w] for w in(a,b)]
SAT="carbon_satin" if "carbon_satin" in MATS else "carbon"; madd("top_ply_long","Top blade: carbon plies along the foot",SAT,a); madd("top_ply_cross","Top blade: carbon plies at 45 degrees","carbon_edge",b)
a,b=plies(foot2-u([ci(x,y,5.3) for x,y in BALL]+[ci(XS,0,3.2)]),fb,fT,5.2,15); cs6=mv(M.cylinder(3.4,6.45,3.15,40),onf(fb,XS,0,-.02))+mv(M.cylinder(2,6.45,6.45,40),onf(fb,XS,0,-2.)); a,b=[[p-cs6 for p in q] for q in(a,b)]
madd("foot_ply_long","Foot blade: carbon plies along the foot",SAT,a); madd("foot_ply_cross","Foot blade: carbon plies at 45 degrees","carbon_edge",b); say("blades")
# ------------------------------------------------ clamp
pc=soften(cs([(-43,-17),(-37,-24.9),(33,-24.9),(37,-20),(37,20),(33,24.9),(-37,24.9),(-43,17)]),4.); holes=u([ci(x,y,3.06) for x,y in BOLTS]+[ci(x,y,2.53) for x,y in DOW]+[ci(x,y,2.06) for x,y in HOLD]+[ci(XS,0,4.06)])
pl=bev(pc-holes,ZP,ZB,.7,.3)-U([M.extrude(c,4.2).translate((0,0,ZP-1)) for c in(rr(9,0,14,26,3),)])
CW=[(x,s) for x in(-16,7.4) for s in(1,-1)]; ZC3=50.
pl=pl+U([M.cylinder(4.3,3.45,3.45,48).rotate((-90,0,0)).translate((x,23. if s>0 else -27.3,ZC3)) for x,s in CW if x>0])      # a nose each side under the front cowl screws: the front cowl must pass the blade, so its own bosses end at 27.4
pl=pl-U([M.cylinder(12,1.56,1.56,24).rotate((-90,0,0)).translate((x,16.5 if s>0 else -28.5,ZC3)) for x,s in CW]); madd("clamp_plate","Clamp plate under the top blade, titanium, threads for the ankle screws","ti",pl)
add("spring_bush","Steel bush in the top blade","steel_ground",chamf(tube(4.5,3.2,8.),.25),[Pos(x,y,ZB) for x,y in BOLTS])
add("hold_screw","Flat screw M4 x 12, holds blade and plate together","steel_black",screw(4,12,"flat"),[Pos(x,y,ZF-.15) for x,y in HOLD]); say("clamp")
# ------------------------------------------------ heel spring: a rubber spool with steel ends; if a bond lets go the rubber stays caught on the lower steel's boss and still carries; two fine ribs, each 7 from the ring, show by eye how far it closes
z0=float(fT(XS))+.02; h=ZP-z0; add("heel_plate_top","Steel end of the heel spring with M8 stud","steel",chamf(cyl(16.,1.5,-1.5),.3)+chamf(cyl(4,7.2,0),.5)-Pos(0,0,-1.6)*extrude(RegularPolygon(4/sqrt(3),6),4.),Pos(XS,0,ZP))
add("heel_plate_low","Steel end of the heel spring, threaded M6","steel",chamf(cyl(16.,1.5),.3)+chamf(cyl(5.5,8.),.5)-cyl(3.06,9.4,-1),Pos(XS,0,z0))
hr=h-3.; prof_=[(0,6.55),(5.55,6.55),(5.55,0)]+[(12.+4.*abs(2*t-1)**8-.02-(.7*exp(-((t-.5)/.04)**2))+.4*sum(exp(-((hr*t-z)/.4)**2) for z in(hr/2-7,hr/2+7)),hr*t) for t in np.linspace(0,1,161)]+[(0,hr)]          # a spool: waist 12, wide only at the steel, where the bond would tear first (chosen by solving 20 shapes, analysis/leg2/heel_fe.py)
add("heel_spring","Rubber of the heel spring, moulded onto its steel ends","rubber",turned(prof_),Pos(XS,0,z0+1.5)); add("grade_ring","Ring that shows the grade of the heel spring","rubber_orange",Torus(12.35,1.05),Pos(XS,0,z0+1.5+hr/2))
add("heel_screw","Flat screw M6 x 12 through the foot blade into the heel spring","steel_black",screw(6,12,"flat"),onf(fb,XS,0,.1)*Rot(180,0,0)); say("heel spring")
# ------------------------------------------------ ball: the two bright bolts
RD=1.2                                                                     # how deep the ring under the head is let into the top blade
g=[(0,1.7),(6.1,1.7),(6.5,1.3),(6.5,.22),(4,.22),(4,-6.4)]                  # flat head 13 across, 1.5 high, on a ring that stands 0.2 proud
for i in range(1,5): g+=[(3.3,-6.4-1.1*i+.55),(4,-6.4-1.1*i)]
add("ball_bolt","Low flat bolt M8, top blade to foot blade","steel_black",turned(g+[(3.4,-11.4),(0,-11.4)])-Pos(0,0,-2.3)*extrude(RegularPolygon(5/sqrt(3),6),5),[Pos(x,y,float(tT(x))) for x,y in BALL])
add("ball_ring","Ring under the bolt's head, let into the top blade","steel_black",chamf(tube(8.5,4.1,RD+.2,-RD),.1),[Pos(x,y,float(tT(x))) for x,y in BALL])
add("ball_nut","Flanged barrel nut M8, glued into the foot blade","steel",turned([(4.06,0),(8.6,0),(9,.4),(9,1.8),(5.25,1.8),(5.25,1.8+5.1),(4.06,1.8+5.1)])-[Rot(0,0,i*60)*Pos(9.3,0,-1)*cyl(1.1,5) for i in range(6)],[Pos(x,y,float(fb(x))-1.8) for x,y in BALL])
madd("ball_liner","Liner between the two blades, stops them fretting","ptfe",between(band(top2.offset(-1.2),X1+.5,140)-u([ci(x,y,5.4) for x,y in BALL]),fT,lambda x:np.maximum(tb(x),fT(x)+.02),1.5)); say("ball")
# ------------------------------------------------ cowl: the leg's outline carried down past the clamp
RIM=pch((-64,92.6),(-50,92.8),(-44,91.8),(-40,89.8),(-36,86.2),(-32,82.7),(-28,79.8),(-24,77.5),(-20,75.5),(-16,74),(-12,72.8),(-8,72.2),(0,72.1),(4,72.6),(8,73.7),(12,75.9),(16,78.9),(20,81.5),(26,83.2),(34,83.6),(50,83.6))
def sect(z,o):
    """outline at height z moved in by o: the layout's oval above z 76, where the boot's lip lies, squarer round the clamp, tucked in below it"""
    s=min(1,max(0,(76-z)/14)); s=s*s*(3-2*s); c,a,b=L.env(max(z,62)); P=L.P+(3.4-L.P)*s; c+=4*s; a+=2*s; b+=.8*s; k=max(0,(55-z)/11)**2; a-=8*k+o; b-=6*k+o; t=np.linspace(0,2*pi,181)[:-1]; f=lambda q:np.sign(q)*abs(q)**(2/P); return np.c_[c+a*f(np.cos(t)),b*f(np.sin(t)),np.full(180,z)]
def stack(R):
    n=len(R[0]); V=np.concatenate(R); a=np.arange(n); b=(a+1)%n; F=[x for j in range(len(R)-1) for x in(np.c_[a+j*n,b+j*n,b+j*n+n],np.c_[a+j*n,b+j*n+n,a+j*n+n])]; t=np.asarray(m3.triangulate([R[0][:,:2]])); F+=[t[:,::-1],t+n*(len(R)-1)]; q=M(m3.Mesh(V.astype("f4"),np.concatenate(F).astype("u4"))); assert q.status()==m3.Error.NoError; return q
ZZ=np.r_[np.arange(44,60,1.),np.arange(60,96,1.5)]; so,si,sg,sh=[stack([sect(z,o) for z in(np.r_[43.,ZZ[1:-1],97] if o>0 else ZZ)]) for o in(0,1.9,3.4,1.5)]; FB_=M.cube((60,90,60)).translate((17,-45,50))+M.cube((60,90,60)).translate((-100,-45,50))
big=rr(0,0,160,90,1); under=lambda f:between(big,flat(20.),f,1.); LOW=pch((-64,55),(-50,49),(-38,46.2),(-20,45.4),(14,45.6),(22,48),(30,54),(38,62.7),(60,63.2))
cowl=(so-si)^(under(RIM)-under(LOW)); cowl=cowl+((so-sg)^(under(RIM)-under(lambda x:RIM(x)-6.2))^FB_)-((so-sh)^(under(lambda x:RIM(x)-1.2)-under(lambda x:RIM(x)-3.65))^FB_)-M.cylinder(14,11.7,11.7,64).rotate((-90,0,0)).translate((-46,-7,92))-M.cylinder(33,9.6,9.6,64).rotate((-90,0,0)).translate((-46,-16.5,92))-M.cube((80,55.2,30)).translate((-4,-27.6,32.7))-M.cube((50,52.4,9.2)).translate((-46,-26.2,53.6))
def shell_y(x,z,o=0.): q=sect(z,o); q=q[q[:,1]>0]; q=q[np.argsort(q[:,0])]; return float(np.interp(x,q[:,0],q[:,1]))
cowl=cowl+U([(M.cylinder(34-y0,3.55,3.55,32).rotate((-90,0,0)).translate((x,y0 if s>0 else -34,ZC3)))^so for x,s in CW for y0 in(27.42 if x>0 else 25.05,)])
cowl=cowl-U([M.cylinder(20,1.65,1.65,24).rotate((-90,0,0)).translate((x,20 if s>0 else -40,ZC3)) for x,s in CW])
SY={x:shell_y(x,ZC3)-.25 for x,_ in CW}; cone=M.cylinder(1.6,1.5,2.95,32)+M.cylinder(4,2.95,2.95,32).translate((0,0,1.55)); cowl=cowl-U([mv(cone,Pos(x,s*(SY[x]-1.75),ZC3)*Rot(-90 if s>0 else 90,0,0)) for x,s in CW])
cowl=cowl-U([M.cylinder(10,6.2,6.2,32).translate((x,y,69.6))+M.cylinder(30,3.1,3.1,24).translate((x,y,69.6)) for x,y in BOLTS])     # room for washer, head and key
cowl=cowl-U([M.cube((17,6,10)).translate((4,19. if t>0 else -25.,69.6)) for t in(1,-1)])                      # the front half goes on backwards past the heads of the front screws
cowl=cowl-M.extrude(u([ci(x,s*y,r) for x,y,r in((22.4,18.2,7.2),(27,10.5,5),(-32,18.2,7.6),(-39,12,4)) for s in(1,-1)]).hull().offset(.4,RND,2,48),8.6).translate((0,0,61.8))          # the block's flange (v2/ankle.py, raw) and .4 round it
cowl=max(cowl.decompose(),key=lambda q:q.volume()); WIN=(3.,26.,57.8,68.3); win=lambda d:mv(M.extrude(cs([(WIN[0]+d,WIN[2]+d),(WIN[1]-d,WIN[2]+d),(WIN[1]-d,WIN[3]-d),(WIN[0]+d,WIN[3]-d)]).offset(-(4.9-d),RND,2,64).offset(4.9-d,RND,2,64),120),Pos(0,60,0)*Rot(90,0,0))      # a long low pane each side in the front half, clear of the step in front and of the screws below: the blade is seen where it runs in under the block; the plate shows below the edge
_s=lambda o:stack([sect(z,o) for z in np.arange(48,79,1.)]); pane=(_s(0)-_s(1.05))^win(.06); glue=(_s(1.05)-_s(1.15))^(win(.1)-win(1.2)); cowl=cowl-(win(0)-_s(1.15))-win(1.3)
cb,cf=[max((cowl^M.cube((100,100,100)).translate((x0,-50,20))).decompose(),key=lambda q:q.volume()) for x0 in(-104.08,-3.92)]; print("cowl halves mm3",round(cb.volume()),round(cf.volume()))          # in two halves, .16 apart: the flange is wider than the leg above it, so the front half goes on when the foot is on
madd("cowl","Ankle cowl, rear half: carbon shell round the clamp, groove for the boot","carbon",cb); madd("cowl_front","Ankle cowl, front half: comes off first when the foot is changed","carbon",cf); add("cowl_screw","Flat screw M3 x 8, cowl to clamp plate","steel_black",screw(3,8,"flat"),[Pos(x,s*SY[x],ZC3)*Rot(-90 if s>0 else 90,0,0) for x,s in CW]); say("cowl"); two=lambda q:[t for t in sorted(q.decompose(),key=lambda t:-t.volume())[:2]]
for q,i,nm,mt in((pane,"cowl_pane","Clear pane in the front cowl, smoked, bonded flush: shows the clamp","glass"),(glue,"cowl_pane_bond","Elastic adhesive under the cowl's pane","silicone_dark")):
    for t in two(q): madd(i+("_left" if t.bounding_box()[1]>0 else "_right"),nm+(", left" if t.bounding_box()[1]>0 else ", right"),mt,t)
# heel skirt: the leg's cooling air leaves behind the clamp; trousers would close the cowl there, so soft silicone carries the opening down to z 42, open in front towards the heel spring; the lower blade stays clear of it until the heel is pressed in by 17 mm
thin=lambda x,o:-.5+(o+.5)*np.clip((-34.-x)/9,0,1)                           # the free side edges run out from full thickness to .5
def skirt(lv):
    q=[]
    for z,o in lv:
        a=sect(56.,0.); b=sect(56.,-1.); q.append(np.c_[a[:,:2]+(b-a)[:,:2]*np.minimum(-thin(a[:,0],-o),o)[:,None],np.full(180,z)])
    return stack(q)
sk=(skirt([(42.,.8),(42.4,1.2),(43.,1.4),(57.,1.4),(59.6,.5)])-stack([sect(56.,-.02)*[1,1,0]+[0,0,z] for z in(10.,70.)]))^M.cube((60,100,60)).translate((-94,-50,10))
R6=M.cube((12.,120,12.)).translate((-40.,-60,36.))-M.cylinder(120,6,6,64).rotate((90,0,0)).translate((-40.,60,48.)); sk=sk-R6                    # lower corners round, 6
madd("heel_skirt","Soft skirt at the heel: keeps cloth off the outlet of the cooling air","silicone_dark",max(sk.decompose(),key=lambda q:q.volume())); say("skirt")
# ------------------------------------------------ sole: one piece, as thick as a boot's sole, comes off without touching the blades' screws: hooked over the toes, a steel bar over the heel blade with two screws
E1,E2,ZG=4.,60.,L.FLOOR_Z                                                  # between x 4 and 60 the blade stands free of the foam, as it did on its two short soles
smooth=lambda x,a,b:(lambda t:t*t*(3-2*t))(np.clip((np.asarray(x,float)-a)/(b-a),0,1))
gr=lambda x:B(x)+ZG+np.maximum(0,np.asarray(x,float)-160)**2/150+np.maximum(0,-50-np.asarray(x,float))**2/100+7.*smooth(x,6,16)*(1-smooth(x,38,66))                  # ground line, rounded up behind x -50 so that the foot rolls on instead of landing on an edge; a heel breast and a raised waist, as on a boot
lug=3.4; base=lambda x:gr(x)+lug; mid=lambda x:gr(x)+lug+1.8
wall=lambda x:np.where(np.asarray(x)<30,20.8+(fb(x)+1.5-20.8)*smooth(x,-60,-30),fb(x)+1.5-2.*smooth(x,68,92)*(1-smooth(x,142,152))+smooth(x,142,152)*(FT(x)+.1))      # rim round the blade, up beside it as far as it stands free: no stone gets in and no dark gap shows; over the toes the rubber lid lies on it
seat=lambda x:fb(x)-.03-3.5*smooth(x,E1-6,E1+6)*(1-smooth(x,E2-6,E2+6))
def loop(c,h=.8):
    """the outline as points h apart, with the way out at each"""
    P=max(c.to_polygons(),key=lambda q:abs(np.sum(q[:,0]*np.roll(q[:,1],-1)-np.roll(q[:,0],-1)*q[:,1]))); Q=np.r_[P,P[:1]]; w=np.r_[0,np.cumsum(np.hypot(*np.diff(Q,axis=0).T))]; n=int(w[-1]/h); t=np.arange(n)*w[-1]/n; P=np.c_[np.interp(t,w,Q[:,0]),np.interp(t,w,Q[:,1])]; d=np.roll(P,-2,0)-np.roll(P,2,0); return P,np.c_[d[:,1],-d[:,0]]/np.hypot(*d.T)[:,None]
def round_(c,R,f,k=lambda x:np.ones_like(x),up=1,n=10,high=8.):
    """the tool that rounds the edge of outline c at height f(x) with radius R (as deep as k(x) says): one closed band with a true arc, no terraces"""
    P,N=loop(c); q=np.linspace(0,pi/2,n+1); S=[(-.6,-R)]+[(R*(1-cos(a)),-R*(1-sin(a))) for a in q]+[(R+.02,high),(-.6,high)]; m=len(P); V=[]
    for d,z in S: v=P-N*d; V.append(np.c_[v,f(v[:,0])+up*(z*k(v[:,0]) if z<0 else z)])
    j,i=np.meshgrid(np.arange(len(S)),np.arange(m),indexing="ij"); J=(j+1)%len(S); I=(i+1)%m; a,b,c_,d=[(x*m+y).ravel() for x,y in((j,i),(j,I),(J,I),(J,i))]; F=np.concatenate([np.c_[a,b,c_],np.c_[a,c_,d]]); V=np.concatenate(V)
    t=M(m3.Mesh(V.astype("f4"),F.astype("u4"))); t=t if t.volume()>0 else M(m3.Mesh(V.astype("f4"),F[:,::-1].astype("u4"))); assert t.status()==m3.Error.NoError and t.volume()>0,t.status(); return t
PL=cs(*OUT_.to_polygons()); _ol,_on=loop(PL.offset(2.6,RND,2,64),1.); _wide=cs(_ol+_on*(2.4*smooth(_ol[:,0],122,158)+1.4*smooth(_ol[:,0],6,30)*(1-smooth(_ol[:,0],78,104))+4.*np.clip(_on[:,0],0,1)**2*np.clip(1-(_ol[:,1]/44)**2,0,1)*(_ol[:,0]>150))[:,None])      # wider at the toes, and where the rim stands beside the free blade
full=soften(u([_wide,band(PL.offset(7.,RND,2,64),-99,2),rr(-22,0,98,70,27)]).offset(8,RND,2,64).offset(-8,RND,2,64),9.); full=band(full,-99,150)+band(soften(full,16.),150,230); full=(full+band(full,-99,-40).hull()).simplify(.03)      # heel without a dent where the two outlines meet: it caught the light like a strip of metal
XB=-51.; HB=onf(fT,XB,0); bar_=lambda o,z0,z1:mv(M.extrude(rr(0,0,12+2*o,62+2*o,2.5+o),z1-z0),HB*Pos(0,0,z0))      # the bar's own frame: x along the blade, z off its top
rand=lambda d:full.offset(-d,RND,2,48)
# no foam in the slit between the toes: the sole could not swing on past it
def side(f,z0,z1,d0,d1,l=2.): return between(f.offset(-d0,RND,2,48)-f.offset(-d1,RND,2,48),z0,z1,l)
fo=between(rand(1.6),mid,seat,2.)+between(rand(1.6)-foot2.offset(.12,RND,2,48)-band(foot2.offset(6,RND,2,48).offset(-6,RND,2,48),120,190),lambda x:seat(x)-.1,lambda x:np.maximum(wall(x)-.02,seat(x)-.05),2.)
drop=lambda d,R:R-sqrt(max(0.,R*R-(R-d)**2))                               # how far a rounded edge lies below its corner, d in from the side
fo=fo-round_(rand(1.5),2.5,wall)      # upper edge of the foam rounded, 2.5
fo=fo-U([M.extrude(u([ci(x,y,9.3),ci(x-34,y,9.3)]).hull(),30).translate((0,0,float(fb(113))-2.)) for x,y in BALL])-mv(rod(0,0,7.,-3,20),onf(fb,XS,0))
PZ,YP=-14.,26.9                                                                    # plate in the foam, below the bar's seat
posts=U([mv(M.cylinder(-PZ+.15,3.,3.,32),HB*Pos(0,s*YP,PZ)) for s in(1,-1)]); plate=mv(M.extrude(rr(1,0,10,56,4.5),1.5),HB*Pos(0,0,PZ-1.5)); hold_=posts+plate; ins=hold_-U([mv(M.cylinder(12,1.65,1.65,24),HB*Pos(0,s*YP,-11.8)) for s in(1,-1)])
hol=U([mv(M.cylinder(40,2.2,2.2,28),HB*Pos(0,s*YP,-2)) for s in(1,-1)])+U([mv(M.cylinder(2.3,2.2,4.5,32)+M.cylinder(3,4.5,4.5,32).translate((0,0,2.29)),HB*Pos(0,s*YP,1.75)) for s in(1,-1)])
hb=mv(bev(rr(0,0,12,62,2.5),.2,4.2,.4,.7),HB)-hol
fo=fo-hold_-bar_(.6,-.1,30)-mv(M.cylinder(20,3.05,3.05,32),HB*Pos(0,YP,PZ+.1))-mv(M.cylinder(20,3.05,3.05,32),HB*Pos(0,-YP,PZ+.1))
# tread: a row of blocks along the edge, arrow blocks inside
ed=full-full.offset(-9.5,RND,2,48); inn=full.offset(-11.6,RND,2,48); cuts=u([cs([(x-1.2,-60),(x+1.2,-60),(x+1.2,60),(x-1.2,60)]) for x in np.arange(-74,166,12.5)]); ch=[]
for x in np.arange(-80,205,11.):
    up=-1 if x<20 else 1
    for y in np.arange(-48,49,16.): sh=(1 if round((x+80)/11)%2 else 0)*8; ch.append([(x,y+sh-6.4),(x+4.6*up,y+sh),(x,y+sh+6.4),(x+5.6,y+sh+6.4),(x+5.6+4.6*up,y+sh),(x+5.6,y+sh-6.4)])
lugs=((ed-cuts)+(u([cs(c) for c in ch])^inn)); lugs=u([t for q in lugs.decompose() for t in q.offset(-1.1,RND,2,16).offset(1.1,RND,2,16).decompose() if t.area()>16.])
tr=between(full,base,mid,2.)+between(lugs.offset(-.35,RND,2,16),gr,lambda x:gr(x)+.5,2.)+between(lugs,lambda x:gr(x)+.45,lambda x:base(x)+.05,2.)
rub=lambda x:np.where(np.asarray(x)<60,mid(x)+5.,mid(x)+5.+smooth(x,120,150)*(wall(x)-mid(x)-5.))                              # the rubber's edge climbs a little all round, and right up over the toes
tr=tr+between(full-rand(1.55),lambda x:mid(x)-.1,rub,2.)-between(full-rand(.5),lambda x:rub(x)-.5,lambda x:rub(x)+4,2.)
LG=.4                                                                    # room between blade and hook: the sole swings on round the centre of the toes' own bow (x 124, z 184), prove step foot.071
lp=band(full-PL.offset(-13,RND,2,64),150,230); lp=lp.offset(-5.5,RND,2,64).offset(5.5,RND,2,64)      # the hook from above: a horseshoe with round ends
lid=between(lp,lambda x:fT(x)+LG,lambda x:fT(x)+LG+2.4,2.)+between(lp-foot2.offset(.12,RND,2,48),lambda x:wall(x)-.3,lambda x:fT(x)+LG+2.4,2.); tr=tr+lid
top=lambda x:fT(x)+LG+2.4; toes=M.cube((90,200,90)).translate((140,-100,-20)); tr=tr-(round_(lp,2.2,top)^toes)      # its edge falls softly to the blade
tr=tr-(round_(full,4.5,top,lambda x:smooth(x,138,158),n=14)^toes)      # upper edge at the toes rounded, 4.5
tr=tr-round_(full,1.2,gr,up=-1,n=5)      # lower edge rounded, 1.2
fo=fo-tr
for h0,h1 in((0.,.9),(9.,9.9)): fo=fo-between(band(rand(1.5)-rand(2.5),-99,134),lambda x,h=h0:rub(x)+h,lambda x,h=h1:rub(x)+h,2.)      # a groove along the rubber's edge, and the mould's parting line above it
tr=snap(max(tr.decompose(),key=lambda q:q.volume()).as_original().simplify(.02)); madd("outsole","Rubber sole: tread, edge, hook over the toes","rubber",tr); fo=max((fo-tr).decompose(),key=lambda q:q.volume()).as_original().simplify(.01); madd("midsole","Foam body of the sole, one piece from heel to toes","foam",fo)
_t=rand(1.6); _v=ins.to_mesh().vert_properties[:,:3]; _o=_t.offset(-1.3,RND,2,48); _b=[q for q in _v if (ci(q[0],q[1],.05)-_o).area()>1e-4]; print("steel in the foam: points with less than 1.3 of foam outside them",len(_b),"" if not _b else np.array(_b).round(1)[:6].tolist())
madd("sole_plate","Steel plate with two threaded posts, moulded into the sole's heel","steel",snap(ins)); madd("heel_bar","Bar over the heel blade, holds the sole on the foot","steel_black",snap(hb))
add("heel_bar_screw","Flat screw M4 x 12, bar to sole","steel",screw(4,12,"flat"),[HB*Pos(0,s*YP,4.05) for s in(1,-1)])
print("sole mm3: rubber",round(tr.volume()),"foam",round(fo.volume()),"thick under heel and ball",round(float(fb(-42)-ZG),1),round(float(fb(113)-ZG),1)); say("sole")
# ------------------------------------------------ print on the top blade
madd("label","Print on the top blade: side, size, spring grade, when to look at the heel spring and change it","label",[bend(text(t,z,.05).rotate((0,0,-90)).translate((x,0,.02)),tT,2.) for t,z,x in((("R" if HAND>0 else "L")+"  26",4.6,101.5),("SPRING 6",2.1,96.4),("LOOK AT HEEL EVERY 3 MONTHS",2.1,92.9),("NEW: 6 MONTHS, TO 80 KG 12",2.1,89.4))])
K.done(); say("done")
import sizes; sizes.check("foot")
