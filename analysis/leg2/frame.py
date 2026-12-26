"""python analysis/leg2/frame.py [A|B|before ...] [--report]     strength and stiffness of the shank's metal: two side frames, their cross members and the screws between them, for a wearer of 100 kg.
The shape is taken from the solids of v2 (meshes of frame and ankle). Frames and members are joined only where a screw sits (a disc of 8 or 10 mm; the rest of each face may slide or open) and, for the ankle's stop bridge, where its top bears on the frames' ledges. Solved with CalculiX on ten-node tetrahedra.
Loads: every case is one force along one line, as in ISO 10328 (research/loads/loads.md: from open papers that restate it, the standard itself was not read) or as in a stumble: its moments, 210 Nm at the knee and 153 Nm at the ankle for 100 kg, and the 1960 N down are the published means of seven people (King 2019, the table in analysis/gait/README.md); the 295 N backwards and the 374 N sideways are assumed. The push reaches the shank through two knee bearings and the knee drive's trunnions (or the stop at the knee arch) and leaves it
through two ankle bearings and the ankle drive's trunnions (or the stop bridge). The two sets balance; three nodes are held only to stop the body drifting, and what is left over is printed.
The ankle's needle bearings slide along the shaft: sideways force enters one ear only (the one the shaft's thrust washer pushes on), and the shaft is not counted as a tie between the ears.
Not in here: slip of the screws in the stress picture (worked by hand from the forces found), contact, the frames' own weight, heat. Nothing has been built or tested."""
import os,sys,json,subprocess,time
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ.setdefault(k,"4")
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(os.path.dirname(HERE)); sys.path[:]=[p for p in sys.path if os.path.abspath(p or ".")!=os.path.join(ROOT,"v2")]
import manifold3d as m3
from math import *
sys.path.append(os.path.join(ROOT,"v2")); import layout as L
import allow
W=os.path.expanduser(os.environ.get("FE_DIR","~/v2/fe")); os.makedirs(W,exist_ok=True); E,NU=71000.,.33          # 7075: 71 GPa, textbook value
MEMBERS=["knee/stop_arch","bridge_rear","bridge_calf","ring_mid","shelf_top"]; OLD=["arch_knee","arch_ankle","bridge_rear","bridge_calf","ring_mid","ring_low","shelf_top"]
KY,AY,KTY,ATY=39.5,24.6,36.,30.5                    # half distances of the bearings and of the trunnion bushes
MESH=dict(A=(6.0,.3),B=(4.0,.2),C=(2.5,.12),before=(6.0,.3))
# ---------------------------------------------------------------- shape
def man(V,F):
    for d in(4,3,2):
        U,inv=np.unique(np.round(V,d),axis=0,return_inverse=True); f=inv.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
        m=m3.Mesh(U.astype("f4"),f.astype("u4")); m.merge(); q=m3.Manifold(m)
        if q.status()==m3.Error.NoError and q.volume()>0: return q
    raise SystemExit("open mesh")
class Mod:
    def __init__(s,m,npz=None,js=None): s.Z=np.load(npz or f"{ROOT}/v2/mesh/{m}.npz"); s.P={p["id"]:p for p in json.load(open(js or f"{ROOT}/v2/out/{m}.json"))["parts"]}
    def V(s,i): v=s.Z[i+":v"]; return v/1000. if v.dtype.kind=="i" else v.astype(float)
    def T(s,i): return np.array(s.P[i]["T"]).reshape(-1,3,4)
    def solid(s,i): return man(s.V(i),s.Z[i+":f"].astype(int)).transform(s.T(i)[0])
def bridge(A,old):
    """the ankle's stop bridge: its own solid if it stands where the frames take it, else a plain plate of the agreed size"""
    b=A.solid("stop_bridge"); lo,hi=b.bounding_box()[2],b.bounding_box()[5]
    if old or (lo>150 and hi<175): return b,"the ankle's solid"
    x=np.linspace(-12,16,29); P=[(float(q),19.6) for q in x]; q=np.array(P+[(a,-y) for a,y in P[::-1]])
    if np.sum(q[:,0]*np.roll(q[:,1],-1)-np.roll(q[:,0],-1)*q[:,1])<0: q=q[::-1]
    return m3.CrossSection([q]).extrude(13.4).translate((0,0,154.6)),"a plain plate of the agreed size, not yet the ankle's solid"
def loft(half):
    """a stack of flat outlines (z, points) as one solid"""
    zs=[z for z,_ in half]; n=len(half[0][1]); V=np.concatenate([np.c_[p,np.full(n,z)] for z,p in half]); F=[]; a=np.arange(n); b=(a+1)%n
    for i in range(len(zs)-1): o=i*n; F+=[np.c_[o+a,o+b,o+n+b],np.c_[o+a,o+n+b,o+n+a]]
    V=np.concatenate([V,[[*half[0][1].mean(0),zs[0]],[*half[-1][1].mean(0),zs[-1]]]]); e=(len(zs)-1)*n; k=len(V); F+=[np.c_[b,a,np.full(n,k-2)],np.c_[e+a,e+b,np.full(n,k-1)]]
    m=m3.Manifold(m3.Mesh(V.astype("f4"),np.concatenate(F).astype("u4"))); assert m.status()==m3.Error.NoError; return m
def gap():
    """a layer from 5.5 to 7.1 below the skin, beside the frames only: members end there, so that they meet the frames at the screws and nowhere else"""
    zs=np.arange(100.,490.,2.); T=2*pi*np.arange(240)/240; e=lambda z,o:(lambda c,a,b:np.c_[c+(a-o)*np.sign(np.cos(T))*np.abs(np.cos(T))**(2/L.P),(b-o)*np.sign(np.sin(T))*np.abs(np.sin(T))**(2/L.P)])(*L.env(z))
    bx=[(z,(lambda c,a,b:np.array([(c-.6*a-1.2,-99),(c+.6*a+1.2,-99),(c+.6*a+1.2,99),(c-.6*a-1.2,99)]))(*L.env(z))) for z in zs]
    return (loft([(z,e(z,5.5)) for z in zs])-loft([(z,e(z,7.1)) for z in zs]))^loft(bx)
def shape(old):
    F=Mod("frame",os.path.expanduser("~/v2/frame/before_frame.npz"),os.path.expanduser("~/v2/frame/before_frame.json")) if old else Mod("frame"); A=Mod("ankle"); br,what=bridge(A,old); print("stop bridge:",what)
    G=gap(); S=[F.solid(k) for k in["frame_left","frame_right"]]+[((Mod(k.split("/")[0]).solid(k.split("/")[1]) if "/" in k else F.solid(k))-G) for k in(OLD if old else MEMBERS)]+[br-G]; J=[]; FLAT=[]
    for i in F.P:
        if i.startswith("member_screw") or i.startswith("bridge_screw_m5"):
            for t in F.T(i): J.append((t[:,3]+t[:,2]*(3.2 if i=="member_screw_m3" else 1.3 if t[0,3]<-20 and not old else .15),t[:,2],5. if "m5" in i else 4.)); FLAT.append(i.endswith("rear"))
    if old: J+=[(np.array([x,s*L.width_at(x,130),130.]),np.array([0,s,0.]),4.) for x in(-9.5,8) for s in(1,-1)]
    for k,(p,n,r) in enumerate(J):                                     # p on the skin, n outwards: the screw fills its hole, the disc bridges the 0.05 between the faces
        z=np.array(n,float); x=np.cross([0,0,1.],z); x/=np.linalg.norm(x); y=np.cross(z,x); M=np.c_[x,y,z,p]
        S+=[m3.Manifold.cylinder(1.5,r,r,32).translate((0,0,-7.5)).transform(M),m3.Manifold.cylinder(9.6,.55*r,.55*r,24).translate((0,0,-10.)).transform(M)]
        if k<len(FLAT) and FLAT[k]:                     # the rear bridge's feet are flat, 0.08 from the frame's pad at |y| 20.4
            q=p-z*(abs(p[1])-20.36)/abs(z[1]); S+=[m3.Manifold.cylinder(.7,r,r,32,True).rotate((90,0,0)).translate(tuple(q)),m3.Manifold.cylinder(13.,.55*r,.55*r,24).translate((0,0,-13.4)).transform(M)]
    if not old:
        for s in(1,-1): S.append(m3.Manifold.cube((14.,2.0,.9),True).translate((-1.,s*18.4,168.05)))      # the bridge's top edge under the ledge
        a=Mod("knee").solid("stop_arch")-G; bx=lambda x0,x1,z0,z1:m3.Manifold.cube((x1-x0,120.,z1-z0)).translate((x0,-60.,z0)); S+=[a.translate((0,0,-.1))^bx(0,40,464.2,464.6),a.translate((-.1,0,0))^bx(8.7,9.1,464.2,482)]      # the arch's feet on the frames' ledges and against their walls: the push presses both together, so they are joined there
    m=m3.Manifold.batch_boolean(S,m3.OpType.Add); q=sorted(m.decompose(),key=lambda a:-a.volume()); print("bodies",len(q),[round(a.volume()/1000,2) for a in q[:4]],"cm3"); return q[0],J
def tets(name,h,eps,old=False):
    f=f"{W}/{name}.npz"
    if os.path.exists(f): z=np.load(f); return z["V"],z["T"],z["J"]
    import pytetwild; m,J=shape(old); g=m.simplify(float(os.environ.get("SIMP",".1"))).to_mesh(); print("triangles",len(g.tri_verts),flush=True); V=np.asarray(g.vert_properties)[:,:3].astype(float); F=np.asarray(g.tri_verts).astype(np.int32); D=np.linalg.norm(np.ptp(V,axis=0)); t=time.time()
    X,T=pytetwild.tetrahedralize(V,F,edge_length_abs=h,epsilon=eps/D,num_threads=int(os.environ["OMP_NUM_THREADS"]),stop_energy=30.,quiet=True); v=lambda X,T:np.einsum("ij,ij->i",X[T[:,1]]-X[T[:,0]],np.cross(X[T[:,2]]-X[T[:,0]],X[T[:,3]]-X[T[:,0]]))/6
    a=v(X,T); T[a<0]=T[a<0][:,[0,2,1,3]]; print(name,len(T),"tetrahedra, volume",round(abs(a).sum()/1000,2),"of",round(m.volume()/1000,2),"cm3,",round(time.time()-t),"s",flush=True); J=np.array([np.r_[p,n,r] for p,n,r in J]); np.savez(f,V=X,T=T,J=J); return X,T,J
def second(V,T):
    e=np.array([(0,1),(1,2),(0,2),(0,3),(1,3),(2,3)]); P=np.sort(T[:,e].reshape(-1,2),1); U,inv=np.unique(P,axis=0,return_inverse=True); return np.concatenate([V,V[U].mean(1)]),np.c_[T,inv.reshape(-1,6)+len(V)]
# ---------------------------------------------------------------- loads
A3=lambda *q:np.array(q,float)
def kdir(phi): a=radians(130+phi); d,_=L.line(L.K_TRUN,(54*cos(a),500+54*sin(a))); return A3(d[0],0,d[1])      # the knee drive's line at this bend
UB=A3(-.21,0,.98)                                                                                              # the helper spring's push on the stop bridge (from the ankle's owner)
def cases():
    C={}
    def iso(F,top,bot): p,q=A3(top[0],top[1],650.),A3(bot[0],bot[1],0.); u=(q-p)/np.linalg.norm(q-p); return dict(f=F*u,p=p)
    I=((82,79),(-48,-45)); II=((55,40),(129,19))        # forward, outward at 650 and at 0: geometry of ISO 10328 P5 as restated in PMC10443464. Outward is +y here; only the slot for the brake lever makes the two sides differ
    C["ISO I once, 4480 N"]=dict(**iso(4480,*I),knee="stop",ankle="drive"); C["ISO II once, 4025 N"]=dict(**iso(4025,*II),knee="stop",ankle="stop")
    C["ISO I each step, 1380 N"]=dict(**iso(1380,*I),knee="stop",ankle="drive",cyc=1); C["ISO II each step, 1250 N"]=dict(**iso(1250,*II),knee="stop",ankle="drive",spring=4000.,cyc=1)
    C["stumble, 210 Nm bends the knee at 32 deg"]=dict(f=A3(-295.,-374.,-1960.),p=A3(-210000/1960.,25,500.),knee=32.,ankle="drive")      # 374 N sideways: the slant of ISO line I (0.19), assumed for a stumble; walking has about a tenth of the vertical force (Nilsson and Thorstensson 1989, PubMed 2782094: abstract only, read through NCBI's public interface, full paper not opened)
    C["step after, 153 Nm over the toe"]=dict(f=A3(0.,-374.,-1960.),p=A3(153000/1960.,20,92.),knee="stop",ankle="drive",spring=5600.)
    C["push-off with helper spring, each step"]=dict(f=A3(-120.,-150.,-1130.),p=A3(150000/1130.,15,92.),knee="stop",ankle="drive",spring=5600.,cyc=1)
    C["front stop met, 10 kN"]=dict(f=A3(0.,-374.,-1960.),p=A3(10000*17.7/1960.,20,92.),knee="stop",ankle="stop")
    C["dead motor, 26.8 kN on the front stop, once"]=dict(f=A3(0.,-400.,-4025.),p=A3(26800*17.7/4025.,20,92.),knee="stop",ankle="stop",ult=1)      # 26.8 kN: from the ankle's owner, ISO 10328 ultimate load with the motor not holding
    C["kneeling back on this knee, 100 kg"]=dict(kneel=1.); C["falling back on this knee, three times that"]=dict(kneel=3.,ult=1)      # knee bent to its end stop at 112 deg, shin flat on the floor, motor dead: from the knee's owner; the three is assumed
    C["twist 50 Nm"]=dict(twist=50000.); C["sideways 374 N at the foot"]=dict(side=374.); return C
FRZ,FRY=476.,35.                                         # where the floor carries the frames' front edges under the knee brow, assumed: the brow's screws hand it on
def wrench(c):
    """list of ((place, side), force) on the shank"""
    k,a=A3(0,0,500.),A3(0,0,92.)
    if "twist" in c: t=c["twist"]; return [(("knee",s),A3(-s*t/2/KY,0,0)) for s in(1,-1)]+[(("ankle",s),A3(s*t/2/AY,0,0)) for s in(1,-1)]
    if "kneel" in c:                                     # 981 N of body stand on the thigh 157 below the knee and 25 to one side; the head pushes the arch at its two wedges, the shaft pulls the seats back, the floor carries at the brow and, by the foot, at the ankle
        n=c["kneel"]; A=A3(5401.,0,1775.); W=981.; d=310.; o=[(("wedge",s),n*A/2) for s in(1,-1)]+[(("knee",s),n*A3((W-A[0])/2-s*d,0,-A[2]/2)) for s in(1,-1)]
        my=(474.2-500)*A[0]-8.5*A[2]; ra=(my+W*(500-FRZ))/(FRZ-92.)*-1; rb=W-ra; e=-2*d*KY/W                    # floor: rb at the brow, ra at the ankle, both |e| to the side that carries more
        return o+[(("front",s),n*A3(-rb*(1+s*e/FRY)/2,0,0)) for s in(1,-1)]+[(("ankle",s),n*A3(-ra*(1+s*e/AY)/2,0,0)) for s in(1,-1)]
    if "side" in c:                                      # +y on one ear at the ankle, held at the knee: force on one side plate and a couple of vertical forces
        f=c["side"]; return [(("ankle",1),A3(0,f,0)),(("knee",-1),A3(0,-f,0))]+[(("knee",s),A3(0,0,-s*f*408./2/KY)) for s in(1,-1)]
    o=[]; ks=A3(37.5*cos(radians(330)),0,500+37.5*sin(radians(330))); ku=A3(cos(radians(240)),0,sin(radians(240))); bt=A3(3.06,0,162.)
    for ctr,sg,J,Y in((k,1,"knee",KY),(a,-1,"ankle",AY)):
        f=sg*c["f"]; M=np.cross(c["p"]-ctr,f); how=c[J]; Q=np.zeros(3); my=M[1]
        if J=="ankle" and c.get("spring"): u=UB*c["spring"]; o.append((("bridge",0),u)); Q=Q+u; my-=np.cross(bt-ctr,u)[1]
        if J=="knee": dr=("ktrun",A3(L.K_TRUN[0],0,L.K_TRUN[1]),kdir(how if isinstance(how,float) else 0.)); st=("archknee",ks,ku)
        else: dr=("atrun",A3(L.A_TRUN[0],0,L.A_TRUN[1]),A3(L.A_DIR[0],0,L.A_DIR[1])); st=("bridge",bt,UB)
        w,t,u=st if how=="stop" else dr; q=my/np.cross(t-ctr,u)[1]
        if how=="stop" and q<0: w,t,u=dr; q=my/np.cross(t-ctr,u)[1]                 # a stop cannot pull: then the drive carries it
        Q1=q*u; Q=Q+Q1; o+=[((w,s),Q1/2) for s in(1,-1)] if w in("ktrun","atrun") else [((w,0),Q1)]; R=f-Q
        for s in(1,-1): o.append(((J,s),A3(R[0]/2-s*M[2]/2/Y,0,R[2]/2+s*M[0]/2/Y)))
        o.append(((J,int(np.sign(R[1])) or 1),A3(0,R[1],0)))                       # sideways: into the side the shoulder pushes on
    return o
POINT=lambda w,s:dict(knee=(0,s*KY,500.),ankle=(0,s*AY,92.),ktrun=(L.K_TRUN[0],s*KTY,L.K_TRUN[1]),atrun=(L.A_TRUN[0],s*ATY,L.A_TRUN[1]),archknee=(37.5*cos(radians(330)),0,500+37.5*sin(radians(330))),bridge=(3.06,0,162.),wedge=(8.5,s*19.5,474.2),front=(32.,s*FRY,FRZ))[w]
def spread(X,sn,area,where,f):
    """pressing() with a small turning share added over the same nodes, so that the resultant also runs through the point where the seat is said to carry"""
    i,v=pressing(X,sn,area,where,f); ar=area[i]; c=(X[i]*ar[:,None]).sum(0)/ar.sum(); r=X[i]-c; Mr=np.cross(np.array(POINT(*where))-c,np.array(f,float))-np.cross(r,v).sum(0)
    I=(ar*(r**2).sum(1)).sum()*np.eye(3)-np.einsum("i,ia,ib->ab",ar,r,r); return i,v+ar[:,None]*np.cross(np.linalg.solve(I,Mr),r)
def pressing(X,sn,area,where,f):
    """the force f as forces on the nodes of that seat, pressing only where it pushes; the total is exact"""
    w,s=where; P=X[sn]; f=np.array(f,float); B=dict(knee=(0,500,18.5,35.2,42.1),ankle=(0,92,10.5,19.4,30.),ktrun=(*L.K_TRUN,8.1,30.2,42.),atrun=(*L.A_TRUN,6.,28.5,33.))
    if w in B:
        cx,cz,r,y0,y1=B[w]; dx,dz=P[:,0]-cx,P[:,2]-cz; R=np.hypot(dx,dz); k=(abs(R-r)<.4)&(P[:,1]*s>y0)&(P[:,1]*s<y1); n=np.c_[dx,dz][k]/R[k][:,None]; ar=area[sn][k]; y=P[k][:,1]; h=f[[0,2]]; H=np.linalg.norm(h); out=np.zeros((k.sum(),3))
        if H>1e-9:
            c=n@(h/H); g=np.maximum(c,0)*ar; q=g*c; ym=(q*y).sum()/q.sum(); v=np.c_[g*n[:,0],0*g,g*n[:,1]]; t=v.sum(0)[[0,2]]; v*=H/(t@h/H); out=v
        return sn[k],out+np.outer(ar/ar.sum(),f-out.sum(0))
    if w=="archknee": k=(abs(P[:,1])<22)&(np.hypot(P[:,0]-32.5,P[:,2]-481.25)<5.)      # where the knee's bumpers stand on the stop arch
    elif w=="wedge": k=(P[:,1]*s>12.7)&(P[:,1]*s<26.4)&(np.hypot(P[:,0]-8.5,P[:,2]-474.2)<4.5)
    elif w=="front": k=(P[:,1]*s>33)&(abs(P[:,2]-FRZ)<7.)&(P[:,0]>31.)
    else: k=(abs(P[:,1])<11)&(P[:,2]<158.5)&(P[:,2]>156)&(abs(P[:,0]-3)<9)
    ar=area[sn][k]; return sn[k],np.outer(ar/ar.sum(),f)
# ---------------------------------------------------------------- solve
GP=np.full((4,4),.1381966011250105)+np.eye(4)*(.5854101966249685-.1381966011250105)
def grads(X,T):
    P=X[T[:,:4]]; J=np.stack([P[:,1]-P[:,0],P[:,2]-P[:,0],P[:,3]-P[:,0]],1); det=np.linalg.det(J); I=np.linalg.inv(J); dl=np.concatenate([-(I.sum(2))[:,None,:],np.transpose(I,(0,2,1))],1)      # dl[e,k,:]: gradient of barycentric k
    return np.stack([np.stack([(4*l[i]-1)*dl[:,i] for i in range(4)]+[4*(l[i]*dl[:,j]+l[j]*dl[:,i]) for i,j in((0,1),(1,2),(0,2),(0,3),(1,3),(2,3))],1) for l in GP],1),det/6
def stress(G,U,T):
    g=np.einsum("eqna,enb->eqab",G,U[T]); e=(g+np.swapaxes(g,2,3))/2; la,mu=E*NU/(1+NU)/(1-2*NU),E/2/(1+NU); return 2*mu*e+la*np.trace(e,axis1=2,axis2=3)[...,None,None]*np.eye(3)
def skin(X,T,T4):
    """nodes of the surface and the area each one stands for (a flat six-node triangle carries its load on the middle nodes)"""
    F4=np.sort(T4[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3),1); u,ix,c=np.unique(F4,axis=0,return_index=True,return_counts=True); fa=ix[c==1]; loc=np.array([[0,1,2,4,5,6],[0,1,3,4,8,7],[0,2,3,6,9,7],[1,2,3,5,9,8]])
    S6=T[fa//4][np.arange(len(fa))[:,None],loc[fa%4]]; a=np.linalg.norm(np.cross(X[S6[:,1]]-X[S6[:,0]],X[S6[:,2]]-X[S6[:,0]]),axis=1)/2; area=np.zeros(len(X)); np.add.at(area,S6[:,3:],a[:,None]/3); return np.unique(S6[:,3:]),area
def calculix(job,X,T,held,forces):
    """held: (node, first, last direction); forces: one array of nodal forces a case. Several cases run side by side, each its own CalculiX job. -> displacements [case, node, 3]"""
    from concurrent.futures import ThreadPoolExecutor
    P=int(os.environ.get("PAR","1")); th=os.environ["OMP_NUM_THREADS"]; mesh=f"{job}.mesh"
    with open(mesh,"w") as o:
        o.write("*NODE,NSET=ALL\n"); np.savetxt(o,np.c_[np.arange(1,len(X)+1),X],fmt="%d,%.6f,%.6f,%.6f"); o.write("*ELEMENT,TYPE=C3D10,ELSET=B\n"); np.savetxt(o,np.c_[np.arange(1,len(T)+1),T+1],fmt="%d",delimiter=",")
        o.write(f"*MATERIAL,NAME=AL\n*ELASTIC\n{E},{NU}\n*SOLID SECTION,ELSET=B,MATERIAL=AL\n*BOUNDARY\n"+"".join(f"{n+1},{a},{b}\n" for n,a,b in held))
    def one(k):
        t=time.time(); Fo=forces[k]; n=f"{job}_{k}"; i=np.nonzero(np.abs(Fo).sum(1))[0]
        with open(n+".inp","w") as o:
            o.write(f"*INCLUDE,INPUT={os.path.basename(mesh)}\n*STEP\n*STATIC{os.environ.get('CCX_SOLVER','')}\n*CLOAD\n"); np.savetxt(o,np.c_[np.repeat(i+1,3),np.tile([1,2,3],len(i)),Fo[i].ravel()],fmt="%d,%d,%.8g"); o.write("*NODE PRINT,NSET=ALL\nU\n*END STEP\n")
        r=subprocess.run(["ccx","-i",os.path.basename(n)],cwd=os.path.dirname(os.path.abspath(n)),capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=th)); assert "Job finished" in r.stdout,r.stdout[-1500:]+r.stderr[-500:]
        U=np.zeros((len(X),3)); on=False
        for l in open(n+".dat"):
            q=l.split()
            if l.lstrip().startswith("displacements"): on=True
            elif on and len(q)==4: U[int(q[0])-1]=[float(v) for v in q[1:]]
        for e in("inp","dat","frd","cvg","sta","12d"):
            if os.path.exists(f"{n}.{e}"): os.remove(f"{n}.{e}")
        print(f"    case {k}: CalculiX {time.time()-t:.0f} s",flush=True); return U
    with ThreadPoolExecutor(P) as ex: U=np.array(list(ex.map(one,range(len(forces)))))
    os.remove(mesh); return U
def solve(name):
    h,eps=MESH[name]; old=name=="before"; f=f"{W}/{name}.sol.npz"
    V,T4,J=tets(name,h,eps,old); X,T=second(V,T4); sn,area=skin(X,T,T4); print(name,len(T),"elements,",len(X),"nodes",flush=True)
    C={k:v for k,v in cases().items() if not old or "twist" in v or "side" in v}; near=lambda p:int(np.argmin(np.linalg.norm(X-p,axis=1))); n1,n2,n3=near([-25,42,440]),near([-25,42,200]),near([-25,-42,440]); left={}; Q=[]
    for k,cs in C.items():
        Fo=np.zeros((len(X),3))
        for wh,fv in wrench(cs):
            if old and wh[0]=="ankle": wh=("ankle_old",wh[1])
            i,v=spread_old(X,sn,area,wh,fv) if wh[0]=="ankle_old" else spread(X,sn,area,wh,fv); assert len(i),wh; np.add.at(Fo,i,v)
        left[k]=[round(float(np.linalg.norm(Fo.sum(0))),2),round(float(np.linalg.norm(np.cross(X-[0,0,300],Fo).sum(0)))/1000,3)]; print(f"  {k}: left over {left[k][0]} N, {left[k][1]} Nm",flush=True); assert left[k][0]<1 and left[k][1]<max(.5,.002*float(np.abs(Fo).sum())/1000*50),("the loads do not balance",k,left[k]); Q.append(Fo)
    U=calculix(f"{W}/{name}",X,T,[(n1,1,3),(n2,1,2),(n3,1,1)],Q); np.savez(f,X=X,T=T,U=U,names=np.array(list(C)),J=J,left=json.dumps(left))
# ---------------------------------------------------------------- the same method on a test piece that was measured
NACA=dict(N2=(6.75,1.,2.08),N4=(1.187,3.8,4.26))          # notch radius in inches, scale mm per inch (so that the notch is 6.75 and 4.5 round, as the frame's corners are), measured peak stress over the mean stress in the net section
def testpiece(name,h,eps):
    """NACA Report 1117, figure 1 and table I (https://ntrs.nasa.gov/api/citations/19930092153/downloads/19930092153.pdf): flat aluminium panel 48 in wide, a U-shaped notch 8 in deep in each edge, pulled lengthwise; the peak was measured with strain gauges. Here 6.5 thick like the frame, shortened to 96 in"""
    R,k,K=NACA[name]; t=6.5; W2,d,L2=24*k,8*k,48*k; r=R*k; box=lambda x0,x1,z0,z1:m3.Manifold.cube((x1-x0,t,z1-z0)).translate((x0,-t/2,z0)); m=box(-W2,W2,-L2,L2)
    for s in(1,-1): c=s*(W2-d+r); m-=m3.Manifold.cylinder(3*t,r,r,96,True).rotate((90,0,0)).translate((c,0,0)); m-=box(min(c,s*(W2+9)),max(c,s*(W2+9)),-r,r)
    f=f"{W}/{name}_{h:g}.npz"
    if os.path.exists(f): z=np.load(f); X,T4=z["X"],z["T"]
    else:
        import pytetwild; g=m.simplify(float(os.environ.get("SIMP",".02"))).to_mesh(); V=np.asarray(g.vert_properties)[:,:3].astype(float); F=np.asarray(g.tri_verts).astype(np.int32); D=np.linalg.norm(np.ptp(V,axis=0)); X,T4=pytetwild.tetrahedralize(V,F,edge_length_abs=h,epsilon=eps/D,num_threads=int(os.environ["OMP_NUM_THREADS"]),stop_energy=30.,quiet=True); np.savez(f,X=X,T=T4); print(name,h,len(T4),"tetrahedra",flush=True)
    if os.environ.get("MESHONLY"): return {}
    v=np.einsum("ij,ij->i",X[T4[:,1]]-X[T4[:,0]],np.cross(X[T4[:,2]]-X[T4[:,0]],X[T4[:,3]]-X[T4[:,0]])); T4[v<0]=T4[v<0][:,[0,2,1,3]]; X,T=second(X,T4); sn,ar=skin(X,T,T4); Fo=np.zeros((len(X),3)); S=100.; N=S*2*16*k*t
    for s in(1,-1): i=sn[abs(X[sn][:,2]-s*L2)<.05]; Fo[i,2]+=s*N*ar[i]/ar[i].sum()
    near=lambda p:int(np.argmin(np.linalg.norm(X-p,axis=1))); U=calculix(f"{W}/{name}_{h:g}",X,T,[(near([0,0,0]),1,3),(near([0,0,W2/2]),1,2),(near([W2/3,0,0]),2,2)],[Fo])[0]
    G,vol=grads(X,T); st=stress(G,U,T); dv=st-np.trace(st,axis1=2,axis2=3)[...,None,None]/3*np.eye(3); q=np.sqrt(1.5*np.einsum("eqab,eqab->eq",dv,dv)).max(1); o=np.argsort(-q); v=np.cumsum(vol[o]); c=X[T[o[0],:4]].mean(0)
    return dict(piece=name,edge_mm=h,elements=len(T),nodes=len(X),measured=K,peak=round(float(q[o[0]])/S,3),but_2mm3=round(float(q[o[np.searchsorted(v,2.)]])/S,3),peak_at=[round(float(a),1) for a in c])
def spread_old(X,sn,area,wh,f):
    """the ankle seat of the earlier frame: radius 12"""
    P=X[sn]; R=np.hypot(P[:,0],P[:,2]-92); k=(abs(R-12)<.4)&(P[:,1]*wh[1]>21.6)&(P[:,1]*wh[1]<26.6); ar=area[sn][k]; return sn[k],np.outer(ar/ar.sum(),f)
# ---------------------------------------------------------------- what comes out
SU,SY=505.,435.                                     # 7075-T7351 plate, textbook values, assumed; the fatigue curve of allow.py (T6) is scaled by 505/572
STEPS=2e6                                           # one year of steps on one leg, assumed: 5500 a day
def widths():
    from scipy.interpolate import RegularGridInterpolator as R
    x=np.arange(-60,60.1,2.); z=np.arange(60,540.1,4.); w=np.zeros((len(x),len(z)))
    for i,a in enumerate(x):
        for j,b in enumerate(z):
            try: w[i,j]=L.width_at(a,b)
            except Exception: pass
    return R((x,z),np.nan_to_num(w),bounds_error=False,fill_value=0)
def places(c):
    """name of the region for each element centre"""
    x,y,z=c.T; d=widths()(np.c_[x,z])-np.abs(y); ra=np.hypot(x,z-92); rk=np.hypot(x,z-500); fr=(d<6.9)|(ra<19)|(rk<27)|(np.hypot(x+30,z-308)<13)|(np.hypot(x+20,z-198)<11)|((abs(x+1)<11)&(z>167.9)&(z<173)); o=np.full(len(c),"cross members",dtype=object)
    o[fr]="frame, rest"; o[fr&(z>238)&(z<430)]="frame, windows"; o[fr&(z>115)&(z<=238)]="frame, blade"; o[fr&(z>150)&(z<176)&(abs(x)<16)]="ledge and M5"; o[fr&(z<=115)]="ear"; o[fr&(ra<14.5)]="ear, round the 21 bore"; o[fr&(rk<27)]="knee seat"; return o
def report(name):
    z=np.load(f"{W}/{name}.sol.npz"); X,T,U,J=z["X"],z["T"],z["U"],z["J"]; names=[str(n) for n in z["names"]]; G,vol=grads(X,T); c=X[T[:,:4]].mean(1); C=cases(); R={}; reg=places(c)
    seat=lambda s,y,r,z0:(abs(np.hypot(X[:,0],X[:,2]-z0)-r)<.4)&(X[:,1]*s>y[0])&(X[:,1]*s<y[1]); old=name=="before"
    A=[seat(s,(21.6,26.6) if old else (19.4,30.),12. if old else 10.5,92.) for s in(1,-1)]; Kn=[seat(s,(36.2,39.5),16.,500.) if old else seat(s,(35.2,42.1),18.5,500.) for s in(1,-1)]
    near=[]                                         # elements of each screw's disc, between frame and member
    for p in J: q=c-p[:3]; t=-(q@p[3:6]); r=np.linalg.norm(q+np.outer(t,p[3:6]),axis=1); near.append((t>6.6)&(t<7.05)&(r<p[6]+.3))
    for i,n in enumerate(names):
        u=U[i]; S=stress(G,u,T); dv=S-np.trace(S,axis1=2,axis2=3)[...,None,None]/3*np.eye(3); vm=np.sqrt(1.5*np.einsum("eqab,eqab->eq",dv,dv)); q=vm.max(1); r=dict(stress={})
        for g in sorted(set(reg)):
            k=np.nonzero(reg==g)[0]; o=k[np.argsort(-q[k])]; v=np.cumsum(vol[o]); j=o[min(np.searchsorted(v,2.),len(o)-1)]; r["stress"][g]=dict(peak=round(float(q[o[0]]),1),but_2mm3=round(float(q[j]),1),at=[round(float(a),1) for a in c[j]])        # the peak of a sharp corner grows with a finer mesh; the stress that all but 2 mm3 stay under does not
        a=[u[k].mean(0) for k in A]; b=[u[k].mean(0) for k in Kn]; r["ears_spread_mm"]=round(float((a[0]-a[1])[1]),3); r["ears_shear_mm"]=[round(float((a[0]-a[1])[j]),3) for j in(0,2)]
        r["turn_ankle_to_knee_deg"]=round(degrees(float((a[1]-a[0])[0])/(2*AY)-float((b[1]-b[0])[0])/(2*KY)),3); r["sway_mm"]=round(float((a[0]+a[1]-b[0]-b[1])[1]/2),2); r["screws"]=[]
        for p,k in zip(J,near):
            if not k.any(): raise SystemExit(f"no elements in the screw's disc at {p[:3]}")
            s=np.einsum("e,eqab->ab",vol[k]/4,S[k])/vol[k].sum(); f=s@p[3:6]*pi*p[6]**2; r["screws"].append(dict(at=[round(float(v),1) for v in p[:3]],d=5 if p[6]>4.5 else 4,shear=round(float(np.linalg.norm(f-(f@p[3:6])*p[3:6]))),pull=round(float(f@p[3:6]))))
        if C[n].get("cyc"): r["cyclic"]=True
        R[n]=r
    return dict(elements=len(T),nodes=len(X),left_over=json.loads(str(z["left"])),cases=R)
def judge(out):
    """factors: loads met once against yield (the ultimate load of the dead motor against rupture), loads of each step against a year of steps, screws against slip"""
    fa=float(allow.fat_allow("al",STEPS,0.))*SU/572.; V=dict(fatigue_allowable_MPa=round(fa,1),steps=STEPS); P={4:2900/.2/4,5:5500/.2/5}      # preload in N at 2.9 and 5.5 Nm, torque/(0.2 d); friction of the anodised faces 0.15: both assumed
    for n,q in out.items():
        if n=="before": continue
        w=[]; sl=[]; slc=[]
        for k,r in q["cases"].items():
            for g,s in r["stress"].items(): w.append(((fa if r.get("cyclic") else SU if "dead motor" in k or "falling" in k else SY)/s["but_2mm3"],k,g,s["but_2mm3"],s["at"]))
            for s in r["screws"]: (slc if r.get("cyclic") else sl).append((.15*max(P[s["d"]]-max(s["pull"],0),0)/max(s["shear"],1),k,s))
        for l in(w,sl,slc): l.sort(key=lambda a:a[0])
        V[n]=dict(lowest=[dict(factor=round(a[0],2),case=a[1],where=a[2],MPa=a[3],at=a[4]) for a in w[:10]],slip_once=[dict(factor=round(a[0],2),case=a[1],**a[2]) for a in sl[:4]],slip_each_step=[dict(factor=round(a[0],2),case=a[1],**a[2]) for a in slc[:4]])
    return V
if __name__=="__main__":
    todo=[a for a in sys.argv[1:] if a in MESH]
    if "test" in sys.argv:
        R=[testpiece(n,*MESH[m]) for n in NACA for m in "ABC"]; json.dump(dict(what=testpiece.__doc__,rows=R),open(os.path.join(HERE,"frame_test.json"),"w"),indent=1); [print(json.dumps(r)) for r in R]; sys.exit()
    for n in todo:
        if not os.path.exists(f"{W}/{n}.sol.npz") or "--again" in sys.argv: solve(n)
    f=os.path.join(HERE,"frame.json"); D=json.load(open(f)) if os.path.exists(f) else {}; o=D.get("meshes",{})
    for n in todo or [m for m in MESH if os.path.exists(f"{W}/{m}.sol.npz")]: o[n]=report(n)
    D=dict(what=__doc__.split("\n")[0],verdict=judge(o),meshes=o); json.dump(D,open(f,"w"),indent=1)
    for n,q in o.items():
        print("==",n,q["elements"],"elements")
        for k,r in q["cases"].items(): print(f"  {k}: ears {r['ears_spread_mm']} mm, turn {r['turn_ankle_to_knee_deg']} deg, sway {r['sway_mm']} mm; "+"; ".join(f"{g} {s['but_2mm3']}" for g,s in r["stress"].items()))
    for n,v in D["verdict"].items():
        print(n,v if not isinstance(v,dict) else "")
        if isinstance(v,dict): [print("  ",k,*q) for k,l in v.items() for q in [[json.dumps(a) for a in l[:10]]] for q in [["\n    "+a for a in q]]]
