"""The side frames' thickness as one map over the flat outline: how deep the inner face lies under the leg's skin at every place (x, z). frame.py draws the frames from it; the strength model in analysis/leg2 meshes the same map. Owner: frame and covers.
Every inner corner is what a ball cutter of radius 2 leaves. The seats of the cross members are thicker than the wall beside them and run out softly. The lower blade carries 3 mm more inside along its front and rear rim, the lowest window's front strip 2.5 mm more."""
import numpy as np, shapely as sh, shapely.geometry as sg, layout as L, flat as FT
from scipy import ndimage as nd
G=.25; XS=np.arange(-66.,40.+G/2,G); ZS=np.arange(70.,532.+G/2,G); XX,ZZ=np.meshgrid(XS,ZS,indexing="ij"); E_=np.array([L.env(z) for z in ZS])
WY=np.where(np.abs(XX-E_[:,0][None])<E_[:,1][None],FT.Wv(XX,ZZ),0.)
def D(y):
    """the depth, square to the outline as frame.py bends it, at which the face stands at |y| = y; near the steep edges that is less than WY-y"""
    y=np.broadcast_to(np.asarray(y,float),XX.shape); lo=np.full(XX.shape,-9.); hi=np.full(XX.shape,30.); c,a,b=[E_[:,i][None] for i in range(3)]; u=np.abs(XX-c)
    for _ in range(17): m=(lo+hi)/2; k=b*0+(b-m)*(1-np.clip(u/(a-m),0,.9999)**L.P)**(1/L.P)>y; lo=np.where(k,m,lo); hi=np.where(k,hi,m)
    return (lo+hi)/2
FOOT=[7.275234, -0.070742, 0.031408, 0.728273, -0.052745, -0.001482, 0.293779, -0.01053, -0.005001, 0.08695, -0.012417, 0.014053, 0.05145, -0.009014, 0.002124]      # the knee arch's foot: its face towards the plate, depth along y, fitted to the arch's own solid (0.012 off at most)
def foot(x,z): u,w=(np.clip(x,8.,29.)-18)/9,(np.clip(z,462.,483.)-473)/8; return sum(c*u**i*w**j for (i,j),c in zip([(i,j) for i in range(5) for j in range(3)],FOOT))
POCKET=sg.box(9.,464.4,27.5,481.45).buffer(-.8).buffer(.8,16); FLOOR=[(6.6,.8),(6.7,.41),(6.93,.1),(7.4,0.),(30.,0.)]       # the arch foot's pocket: true walls, corners .8, floor 6.6 under the outline; the foot's edges are broken 1.8, its upright corners 1.0 (v2/knee.py)
BAR=sg.box(-5.1,170.42,10.1,180.62).buffer(-3.1).buffer(3.1,24)          # window of the ankle owner's cross bar
BARTOP=sg.box(-5.05,160.,10.05,179.07).buffer(-3.05).buffer(3.05,24)      # the bar itself (x -5 to 10, top z 179.02, long edges R 3) with .05 of air
SPLIT=[(262.,306.)],[(186.,205.)]                                        # where the rear ledge is left out: the brake's release cable on the left, the ankle's ribbon on the right
WJ=[172.5+9*i for i in range(27)]                                        # heights of the joints between ledge and rear wall, screw and dowel in turn; the calf shell's screws stand halfway between them
CABLE=[(-51.2,300.2,32.9),(-49.9,306.2,33.7),(-48.8,309.2,34.1),(-47.3,312.2,34.7),(-45.3,315.2,35.5),(-42.7,318.2,36.4),(-39.9,321.2,37.6),(-37.,324.2,38.8),(-34.3,327.2,39.9),(-31.7,330.2,40.8),(-29.4,333.2,41.6),(-27.1,336.2,42.2),(-24.6,339.2,42.6)]      # its line on the left frame: x, z, how far out it reaches (v2/loom.py)
def window(WIN): return WIN.difference(sg.box(3.25,238.,30.,298.)).buffer(-4.4).buffer(4.4,24)      # the lowest window ends 4.5 further back: the strip in front of it is the most bent place of all
def ledge(left):
    """the strip behind the plate's rear edge, 4.45 to 6.4 deep, that the rear wall lies on"""
    a=sg.Polygon([(float(FT.fx(z,-1))+3.,z) for z in np.arange(162.,410.1,2.)]+[(float(FT.fx(z,-1))-10.,z) for z in np.arange(410.,161.9,-2.)])
    for u,v in SPLIT[0 if left else 1]: a=a.difference(sg.box(-90,u,-30,v))
    return a.buffer(-1.).buffer(1.)
sm=lambda t:.5-.5*np.cos(np.pi*np.clip(t,0,1)); trap=lambda q,a,b,c,e:sm(np.interp(q,[a,b,c,e],[0,1,1,0]))
def ins(p): sh.prepare(p); return sh.contains_xy(p,XX,ZZ)
def dist(m): return nd.distance_transform_edt(~m)*G
def depth(x,y,z):
    """the depth of any point (x, |y|, z) under the outline, on the same scale as the maps"""
    e=np.array([np.interp(z,ZS,E_[:,i]) for i in range(3)]); u=np.abs(x-e[0]); lo=np.full(len(u),-9.); hi=np.full(len(u),50.)
    for _ in range(18): m=(lo+hi)/2; k=(e[2]-m)*(1-np.clip(u/np.maximum(e[1]-m,.1),0,.9999)**L.P)**(1/L.P)>y; lo=np.where(k,m,lo); hi=np.where(k,hi,m)
    return (lo+hi)/2
def closing(h,R): n=int(R/G); q=np.arange(-n,n+1)*G; r2=q[:,None]**2+q[None]**2; f=r2<=R*R+1e-9; b=np.where(f,np.sqrt(np.maximum(R*R-r2,0)),0.); return nd.grey_erosion(nd.grey_dilation(h,footprint=f,structure=b,mode="nearest"),footprint=f,structure=b,mode="nearest")
def inner(left,PF,pockets=None,walls=True):
    """depth of the inner face; walls: the shoulders round the arch's foot stand (else the foot's place is filled up to them, for a cutter to take out)"""
    KT,AT=L.K_TRUN,L.A_TRUN; RT,RS=[np.hypot(XX-x,ZZ-z) for x,z in(KT,AT)]; inP=ins(PF); base=6.5 if pockets is None else 3.5; di=np.full(XX.shape,6.5)
    if pockets is not None: di=np.where(ins(pockets),3.5,di)
    up=lambda h:np.maximum(di,h); more=lambda f:f>.01; lim=D(np.where((ZZ>147)&(ZZ<178.2),20.3,18.3))
    for f in(trap(ZZ,100.,120.,184.5,197.)*sm((XX-3.)/6.),trap(ZZ,121.,138.,168.,182.)*sm((-21.-XX)/6.)): di=up(np.minimum(6.5+3.*f,lim)*more(f))
    f=2.5*trap(ZZ,186.,200.,266.,278.)*sm((XX-3.)/6.); f=np.minimum(f,1.2+3.*np.clip(np.maximum(203.-ZZ,ZZ-213.)/8.,0,1)); di=up((6.5+f)*more(f))
    for a in((6.,18.,279.5,294.5),(11.5,21.,421.5,438.5)): m=(XX>a[0])&(XX<a[1])&(ZZ>a[2])&(ZZ<a[3]); di=up(7.5*m); di=up(base+(7.5-base)*sm(1-dist(m)/8.))
    def plane(m,y,run): return np.where(m,D(y),D(y)-np.maximum(D(y)-base,0)*sm(dist(m)/run))
    di=up(plane((XX>-14.)&(XX<8.)&(ZZ>155.)&(ZZ<167.),19.75,6.)); di=up(plane((XX>-42.)&(XX<-24.5)&(ZZ>142.8)&(ZZ<157.2),20.35,6.))
    da=D(WY-foot(XX,ZZ)); m=(XX>5.8)&(XX<30.)&(ZZ>459.3)&(ZZ<484.4); di=up(4.2+(np.maximum(da,6.5)-4.2)*sm(1-np.maximum(dist(m)-1.,0)/8.)); seat=(XX>9.)&(XX<27.5)&(ZZ>464.4)&(ZZ<481.45)
    o=.6 if walls else 0.; sho=((XX>5.8)&(XX<=9.+o)&(ZZ>463.)&(ZZ<481.45))|((XX>5.8)&(XX<30.)&(ZZ>459.3)&(ZZ<=464.4+o))|((XX>=27.5-o)&(XX<30.5)&(ZZ>463)&(ZZ<484.4))|((XX>20.4)&(XX<30.5)&(ZZ>=481.45-o)&(ZZ<484.4))      # the shoulders reach .6 into the pocket here; POCKET cuts them back to true planes
    di=np.where(sho|(seat&(not walls)),9.5,di)
    for r,y0,r1 in((RT,28.45,14.),(RS,27.5,11.)): di=up(np.where(r<r1+16,D(y0)-np.maximum(r-r1,0)*1.1,0.))
    if not left: di=up(np.where((XX>-38)&(XX<-32)&(ZZ>195)&(ZZ<200.5),D(17.),0))      # boss for the ankle ribbon's block
    for x0,x1,z0,z1,y in((3.,14.5,194.5,220.,27.1),(14.5,20.,196.5,203.5,25.9),*([] if left else [(3.,10.2,185.7,194.5,26.2)])): m=(XX>x0)&(XX<x1)&(ZZ>z0)&(ZZ<z1); di=np.minimum(di,D(y)+np.where(m,0,dist(m)*.45))      # the ankle drive's lug cover swings past here, right also the nose of its ribbon's block on the way in
    free=[(-27.,-15.8,210.,217.,31.7)]+([(5.,12.8,418.5,427.,42.7)] if left else []); 
    for x0,x1,z0,z1,y in free: m=(XX>x0)&(XX<x1)&(ZZ>z0)&(ZZ<z1); di=np.where(m,np.minimum(di,D(y)),di)      # the temperature sensor's lug; the cable adjuster's bracket
    di=np.where((XX>-15.)&(XX<20.)&(ZZ>151.5)&(ZZ<169.5),np.minimum(di,D(19.75)),di)      # the ankle's bridge comes in from the front
    if left:                                 # the brake's release cable runs round the drive's pin: a round groove, .4 of air
        from scipy.spatial import cKDTree; q=np.array(CABLE); t=np.linspace(0,len(q)-1,600); q=np.stack([np.interp(t,np.arange(len(q)),q[:,i]) for i in range(3)],1); d,i=cKDTree(q[:,:2]).query(np.stack([XX,ZZ],-1)); di=np.minimum(di,D(q[i,2]+.4)+np.maximum(d-2.2,0)*1.5)
    di=np.where(inP,di,np.nan); ix=nd.distance_transform_edt(np.isnan(di),return_distances=False,return_indices=True); di=closing(di[tuple(ix)],2.)
    if not left:                             # the knee motor's ribbon lies round this pin: nothing further in than |y| 35.8 beside the boss; and the flat land of its block
        an=np.degrees(np.arctan2(ZZ-KT[1],XX-KT[0]))%360; far=np.where(((an>83)&(an<127))|((an>233)&(an<272)),31.4,21.9); di=np.where((RT>14.6)&(RT<far),np.minimum(di,D(35.8)),di); di=np.where((XX>-46.6)&(XX<-37.2)&(ZZ>324.)&(ZZ<335.7),D(38.45),di); di=np.where((XX>-39.)&(XX<-33.)&(ZZ>184.)&(ZZ<193.),np.minimum(di,D(24.6)),di)
    return np.where(seat&(dist(~seat)>1.6),da,di) if walls else di
def solid(di,face,G2=.5):
    """flat solid (x, z, depth) under the map, its inner edges broken .4 along the outline `face`"""
    import manifold3d as m3; k=int(round(G2/G)); X,Z=XS[::k],ZS[::k]; d=di[::k,::k]; n=(len(X),len(Z)); A,B=np.meshgrid(X,Z,indexing="ij"); e=sh.distance(face.boundary,sh.points(A.ravel(),B.ravel())).reshape(n); d=d-np.clip(.4-e,0,.4)
    i=np.arange(n[0]*n[1]).reshape(n); q=np.stack([i[:-1,:-1],i[1:,:-1],i[1:,1:],i[:-1,1:]],-1).reshape(-1,4); top=np.r_[q[:,[0,1,2]],q[:,[0,2,3]]]; rim=np.r_[i[:-1,0],i[-1,:-1],i[:0:-1,-1],i[0,:0:-1]]; N=n[0]*n[1]; r2=np.arange(len(rim))+N; j=np.roll(np.arange(len(rim)),-1); m=N+len(rim)
    V=np.r_[np.c_[A.ravel(),B.ravel(),d.ravel()],np.c_[A.ravel()[rim],B.ravel()[rim],np.full(len(rim),-8.)],[[X.mean(),Z.mean(),-8.]]]; F=np.r_[top,np.c_[rim,r2,r2[j]],np.c_[rim,r2[j],rim[j]],np.c_[r2,np.full(len(rim),m),r2[j]]]
    q=m3.Manifold(m3.Mesh(V.astype("f4"),F.astype("u4"))); assert q.status()==m3.Error.NoError and q.volume()>0,(q.status(),q.volume()); return q.simplify(.008)
def at(M,x,z): x,z=np.broadcast_arrays(np.asarray(x,float),np.asarray(z,float)); return nd.map_coordinates(M,[np.atleast_1d((x-XS[0])/G),np.atleast_1d((z-ZS[0])/G)],order=1,mode="nearest").reshape(x.shape)
