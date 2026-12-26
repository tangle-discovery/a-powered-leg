"""python analysis/leg2/boot.py [back] [front] [--h 1.0] [--shape FILE] [--test]     how the ankle boot folds: both rubber halves pushed through -20 to 20 degrees, in contact with cowl, block, frame, drive and spring.
Writes analysis/leg2/boot.json and boot_shapes.npz (with -o NAME other names). Loads: none but the foot's turning; rubber as heavy as needed to stay slow (quasi-static), so speeds and the folds' snapping in time are not solved.
Solid eight-node elements, three through the 1.3 wall, large deflection, rubber law neo-Hooke, volume held by one pressure for each element; explicit stepping with damping. The folds are as tight as the wall is thick, so shell theory would not do.
Taken from the drawing (v2/covers.py): the wall with its folds. Left out: the 0.7 lip over the cowl's groove, the round corner. Half model: the plane y = 0 mirrors.
ASSUMED: silicone 35 Shore A, shear modulus 0.465 MPa (Gent's relation between hardness and stiffness, from memory), bulk modulus 20 times that; hem held fast from z 141.5 up; lower edge held where the cowl has its groove; no friction.
--test: stretch of a bar against the formula, and a wavy strip against CalculiX."""
import sys,os,json,re,time,numpy as np
from math import *
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); H=R+"/analysis/leg2/"; NT=int(os.environ.get("FARM_CPUS",4)); os.environ.setdefault("NUMBA_NUM_THREADS",str(NT))
from numba import njit,prange
MU=.465; KB=20*MU; say=lambda *a:print(*a,flush=True); opt=lambda k,d:type(d)(sys.argv[sys.argv.index(k)+1]) if k in sys.argv else d
# ------------------------------------------------------------------ elements
GP=1/sqrt(3); SG=np.array([(a,b,c) for c in(-1,1) for b,a in((-1,-1),(-1,1),(1,1),(1,-1))],float)
def shape_grad(X,E):
    """gradients of the eight corner functions in the rest shape at 2x2x2 points: (elements,8,8,3), and the volume of each point"""
    G=np.zeros((len(E),8,8,3)); W=np.zeros((len(E),8)); Xe=X[E]
    for q,g in enumerate(SG*GP):
        d=np.array([[s[0]*(1+s[1]*g[1])*(1+s[2]*g[2]),s[1]*(1+s[0]*g[0])*(1+s[2]*g[2]),s[2]*(1+s[0]*g[0])*(1+s[1]*g[1])] for s in SG])/8
        J=np.einsum("eai,aj->eij",Xe,d); D=np.linalg.det(J); assert (D>0).all(),("element inside out",int((D<=0).sum())); G[:,q]=np.einsum("aj,eji->eai",d,np.linalg.inv(J)); W[:,q]=D
    return G,W
@njit(parallel=True,fastmath=True,cache=True)
def forces(x,E,G,W,fe,mu_,kb_,sc,st):
    N=len(E); nb=256
    for c0 in prange((N+nb-1)//nb):
        Fq=np.empty((8,10))
        for e in range(c0*nb,min(N,(c0+1)*nb)):
            V=0.; v=0.; mu=mu_*sc[e]; kb=kb_*sc[e]
            for q in range(8):
                a0=a1=a2=b0=b1=b2=d0=d1=d2=0.
                for a in range(8):
                    n=E[e,a]; g0=G[e,q,a,0]; g1=G[e,q,a,1]; g2=G[e,q,a,2]; X=x[n,0]; Y=x[n,1]; Z=x[n,2]
                    a0+=X*g0; a1+=X*g1; a2+=X*g2; b0+=Y*g0; b1+=Y*g1; b2+=Y*g2; d0+=Z*g0; d1+=Z*g1; d2+=Z*g2
                J=a0*(b1*d2-b2*d1)-a1*(b0*d2-b2*d0)+a2*(b0*d1-b1*d0); V+=W[e,q]; v+=J*W[e,q]
                Fq[q,0]=a0; Fq[q,1]=a1; Fq[q,2]=a2; Fq[q,3]=b0; Fq[q,4]=b1; Fq[q,5]=b2; Fq[q,6]=d0; Fq[q,7]=d1; Fq[q,8]=d2; Fq[q,9]=J
            p=kb*(v/V-1.)
            if v<=0: st[e]=1
            for a in range(8): fe[e,a,0]=0.; fe[e,a,1]=0.; fe[e,a,2]=0.
            for q in range(8):
                a0=Fq[q,0]; a1=Fq[q,1]; a2=Fq[q,2]; b0=Fq[q,3]; b1=Fq[q,4]; b2=Fq[q,5]; d0=Fq[q,6]; d1=Fq[q,7]; d2=Fq[q,8]; J=max(Fq[q,9],.05); c=mu*J**(-2/3); I1=a0*a0+a1*a1+a2*a2+b0*b0+b1*b1+b2*b2+d0*d0+d1*d1+d2*d2; s=(p-c*I1/3/J)*W[e,q]; c=c*W[e,q]
                # first Piola stress: c F + s (cofactors of F)
                P0=c*a0+s*(b1*d2-b2*d1); P1=c*a1+s*(b2*d0-b0*d2); P2=c*a2+s*(b0*d1-b1*d0); Q0=c*b0+s*(a2*d1-a1*d2); Q1=c*b1+s*(a0*d2-a2*d0); Q2=c*b2+s*(a1*d0-a0*d1); R0=c*d0+s*(a1*b2-a2*b1); R1=c*d1+s*(a2*b0-a0*b2); R2=c*d2+s*(a0*b1-a1*b0)
                for a in range(8):
                    g0=G[e,q,a,0]; g1=G[e,q,a,1]; g2=G[e,q,a,2]; fe[e,a,0]-=P0*g0+P1*g1+P2*g2; fe[e,a,1]-=Q0*g0+Q1*g1+Q2*g2; fe[e,a,2]-=R0*g0+R1*g1+R2*g2
@njit(parallel=True,cache=True)
def gather(fe,off,idx,f):
    for n in prange(len(off)-1):
        a=b=c=0.
        for k in range(off[n],off[n+1]): e=idx[k]>>3; l=idx[k]&7; a+=fe[e,l,0]; b+=fe[e,l,1]; c+=fe[e,l,2]
        f[n,0]=a; f[n,1]=b; f[n,2]=c
def stretch(x,E,G):
    """largest principal stretch at each point"""
    F=np.einsum("eai,eqaj->eqij",x[E],G); return np.sqrt(np.linalg.eigvalsh(np.einsum("eqki,eqkj->eqij",F,F))[...,2])
class Body:
    def __init__(s,X,E):
        s.X=X; s.E=E.astype(np.int64); s.G,s.W=shape_grad(X,s.E); s.fe=np.zeros((len(E),8,3)); s.st=np.zeros(len(E),np.int64); r=s.E.ravel(); o=np.argsort(r,kind="stable"); s.idx=o.astype(np.int64); s.off=np.r_[0,np.cumsum(np.bincount(r,minlength=len(X)))].astype(np.int64)
        g=(s.G**2).sum((2,3)).max(1); s.sc=np.ones(len(E)); s.g=g; s.weigh()
    def weigh(s):
        r=s.E.ravel(); m=1.5*(KB+4/3*MU)*s.sc*s.g*s.W.sum(1); s.m=np.bincount(r,np.repeat(m/8,8),minlength=len(s.X))                      # weight so that one step is one unit of time everywhere
    def f(s,x,mu=MU,kb=KB): f=np.empty_like(x); forces(x,s.E,s.G,s.W,s.fe,mu,kb,s.sc,s.st); gather(s.fe,s.off,s.idx,f); return f
# ------------------------------------------------------------------ touching: bodies as fields of distance
@njit(parallel=True,cache=True)
def field(x,o,h,D,g):
    """distance and its direction in a field, three-way linear; outside the box: far"""
    n0,n1,n2=D.shape
    for n in prange(len(x)):
        a=(x[n,0]-o[0])/h; b=(x[n,1]-o[1])/h; c=(x[n,2]-o[2])/h; i=int(floor(a)); j=int(floor(b)); k=int(floor(c)); g[n]=0; g[n,0]=9.
        if i<0 or j<0 or k<0 or i>n0-2 or j>n1-2 or k>n2-2: continue
        a-=i; b-=j; c-=k; d=0.; dx=dy=dz=0.
        for p in(0,1):
            for q in(0,1):
                for r in(0,1): v=D[i+p,j+q,k+r]; wa=a if p else 1-a; wb=b if q else 1-b; wc=c if r else 1-c; d+=v*wa*wb*wc; dx+=v*(1 if p else -1)*wb*wc; dy+=v*wa*(1 if q else -1)*wc; dz+=v*wa*wb*(1 if r else -1)
        l=sqrt(dx*dx+dy*dy+dz*dz)+1e-9; g[n,0]=d; g[n,1]=dx/l; g[n,2]=dy/l; g[n,3]=dz/l
@njit(cache=True)
def pairs(x,N,S,face,r,out):
    """nodes of the same face that come near each other although far apart in the wall"""
    m=0; lo=np.array([x[:,0].min(),x[:,1].min(),x[:,2].min()]); c=((x-lo)/r).astype(np.int64); nx=c[:,0].max()+3; ny=c[:,1].max()+3; nz=c[:,2].max()+3; head=-np.ones(nx*ny*nz,np.int64); nxt=-np.ones(len(x),np.int64)
    for i in range(len(x)): k=((c[i,0]+1)*ny+c[i,1]+1)*nz+c[i,2]+1; nxt[i]=head[k]; head[k]=i
    for i in range(len(x)):
        for a in range(3):
            for b in range(3):
                for d in range(3):
                    j=head[((c[i,0]+a)*ny+c[i,1]+b)*nz+c[i,2]+d]
                    while j>=0:
                        if j!=i and face[i]==face[j] and (S[i,0]-S[j,0])**2+(S[i,1]-S[j,1])**2>9. and N[i,0]*N[j,0]+N[i,1]*N[j,1]+N[i,2]*N[j,2]<-.2 and (x[i,0]-x[j,0])**2+(x[i,1]-x[j,1])**2+(x[i,2]-x[j,2])**2<r*r and m<len(out): out[m,0]=i; out[m,1]=j; m+=1
                        j=nxt[j]
    return m
@njit(cache=True)
def selfpush(x,N,pr,m,k,A,f):
    t=0.
    for q in range(m):
        i=pr[q,0]; j=pr[q,1]; d0=x[i,0]-x[j,0]; d1=x[i,1]-x[j,1]; d2=x[i,2]-x[j,2]; g=d0*N[j,0]+d1*N[j,1]+d2*N[j,2]; l=d0*d0+d1*d1+d2*d2-g*g
        if g<0 and g>-1. and l<.8:
            w=-g*k*A[i]*(1-l/.8)*.5; t+=w
            for a in range(3): f[i,a]+=w*N[j,a]; f[j,a]-=w*N[j,a]
    return t
# ------------------------------------------------------------------ the drawn wall
def drawing(path=None):
    src=open(path or R+"/v2/covers.py").read(); sys.path.insert(0,R+"/v2"); import layout as L,manifold3d as m3; sys.path.pop(0)
    ns=dict(np=np,L=L,m3=m3,**{k:getattr(__import__("math"),k) for k in("pi","cos","sin","radians")}); exec(re.search(r"^RIM=.*$",src,re.M)[0],ns); exec(re.search(r"^BOOT=.*$",src,re.M)[0],ns)
    for k in("PP","GAP"):
        q=re.search(r"(?:^|[;,\s])"+k+r"\s*=\s*([^;,#\n]+)",src); ns[k]=eval(q[1],ns)
    i=src.index("    def ringat("); j=src.index("    def tubeof(",i); body="\n".join(l[4:] for l in src[i:j].rstrip().split("\n")); ns["B"]=ns["BOOT"]
    for k in("deep","n","folds","t"):                                       # trial shapes: --deep 3.4 --n 3 --folds 96,136
        if "--"+k in sys.argv: v=sys.argv[sys.argv.index("--"+k)+1]; ns["B"][k]=eval("("+v+")")
    exec(body,ns); g=ns["ringat"]; a=opt("--bulge",0.); z0,z1=eval("("+opt("--bz","94,139")+")")
    if a:                                                                   # the middle of the wall stands out by a, less towards the free side edges
        def ringat(z,off,plain=False): p=g(z,off,plain); w=a*sin(pi*(z-z0)/(z1-z0))**2*np.abs(np.cos(ns["T"]))**.7 if z0<z<z1 else 0.; p[:,0]+=np.sign(np.cos(ns["T"]))*w; return p
        ns["ringat"]=ringat
    q=opt("--lobes","")                                                     # --lobes z0,z1,n,d: the folds of the drawing replaced by n large ones, all standing outwards by d, nothing inside the leg's line
    if q:
        z0,z1,m_,d_=eval("("+q+")"); ns["B"]["deep"]=0.; g=ns["ringat"]
        def ringat(z,off,plain=False): p=g(z,off,plain); w=d_*sin(pi*m_*(z-z0)/(z1-z0))**2*np.abs(np.cos(ns["T"]))**.7 if z0<z<z1 else 0.; p[:,0]+=np.sign(np.cos(ns["T"]))*w; return p
        ns["ringat"]=ringat
    return ns
def wall(which,h,nl,path=None):
    """nodes [column from the middle to the free side edge, row from below, layer from outside]"""
    ns=drawing(path); L=ns["L"]; from scipy.interpolate import PchipInterpolator,interp1d
    rim=PchipInterpolator(*zip(*ns["RIM"])); GAP=ns["GAP"]; back=which=="back"; c0=pi if back else 0.; sg=-1. if back else 1.
    def pt(phi,z,o): ns["T"]=np.atleast_1d(c0+sg*phi); ns["n"]=len(ns["T"]); return ns["ringat"](z,o)                                  # phi from the middle plane towards +y
    def xlim(z):
        c,a,b=L.env(z)[:3]; e=sqrt(max(0,19.55**2-(z-92)**2))
        if back:
            w=c-L.FR*a-GAP-.25 if z>=118 else np.interp(z,(90.4,102.5,117.,118.),(-27.95,-34.75,-38.3,c-L.FR*a-GAP-.25)); return min(w,-e if z<111 else 0)
        return max(c+L.FR*a+GAP+.25 if z>=100 else 17.85,e if z<111.5 else 0)
    ph=np.linspace(0,1.9,1500)
    def edge(z): p=pt(ph,z,0.); ok=p[:,0]<=xlim(z) if back else p[:,0]>=xlim(z); return ph[np.argmin(ok)-1] if not ok.all() else ph[-1]
    zt=ns["BOOT"]["hem"]-.05; zs=np.arange(78.,zt+.01,.5); eg=interp1d(zs,np.convolve(np.pad([edge(z) for z in zs],2,"edge"),np.ones(5)/5,"valid"),fill_value="extrapolate")
    mid=pt(np.linspace(0,float(eg(120)),400),120.,0.); arc=np.linalg.norm(np.diff(mid,axis=0),axis=1).sum(); nc=max(8,round(arc/h)); S=np.linspace(0,1,nc+1)
    def low(s):
        z=92.
        for _ in range(60): x=pt(s*float(eg(z)),z,.65)[0,0]; z=.6*z+.4*(float(rim(x))+.15)
        return z
    zl=np.array([low(s) for s in S]); zf=98.; dz=.62*h; up=np.r_[np.arange(zf,zt,dz),zt] if (zt-zf)%dz>.3*dz else np.r_[np.arange(zf,zt-dz/2,dz),zt]; nb=max(4,round((zf-zl.mean())/dz))
    X=np.zeros((nc+1,nb+len(up),nl+1,3))
    for i,s in enumerate(S):
        for k,z in enumerate(np.r_[np.linspace(zl[i],zf,nb+1)[:-1],up]):
            for l in range(nl+1): X[i,k,l]=pt(s*float(eg(z)),float(z),ns["BOOT"]["t"]*l/nl)[0]
    return X,S,ns
def bricks(n):
    a,b,c=n; I=np.arange(a*b*c).reshape(a,b,c); q=lambda i,j,k:I[i:a-1+i or None,j:b-1+j or None,k:c-1+k or None].ravel(); Q=[q(*p) for p in((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))]; return np.array(Q).T
def right(X,E):
    d=X[E]; v=np.einsum("ei,ei->e",np.cross(d[:,1]-d[:,0],d[:,3]-d[:,0]),d[:,4]-d[:,0]); return E if v.mean()>0 else E[:,[4,5,6,7,0,1,2,3]]
# ------------------------------------------------------------------ neighbours
def turn_(c,a): k,s=cos(radians(a)),sin(radians(a)); return np.array([[k,0,-s,c[0]-k*c[0]+s*c[1]],[0,1,0,0],[s,0,k,c[1]-s*c[0]-k*c[1]]])
def pose(g,a,*_):
    """where a moving group stands at ankle angle a: foot, ankle drive's body and its rod, as in ankle_sweep.py"""
    sys.path.insert(0,R+"/v2"); import layout as L; sys.path.pop(0)
    if g=="foot": return turn_((0,L.ANKLE_Z),a)
    e=turn_((0,L.ANKLE_Z),a)@np.array([L.A_EYE[0],0,L.A_EYE[1],1]); d0=np.subtract(L.A_EYE,L.A_TRUN); d=np.array([e[0],e[2]])-L.A_TRUN; T=turn_(L.A_TRUN,degrees(atan2(d[1],d[0])-atan2(d0[1],d0[0])))
    if g=="arod": u=d/np.hypot(*d); T=T.copy(); T[[0,2],3]+=u*(np.hypot(*d)-np.hypot(*d0))
    return T
def neighbours(which):
    """the fields from a work file, made anew when a drawn solid is newer; BOOT_FIELDS=keep takes the file as it is (on the farm)"""
    f=os.path.expanduser(os.environ.get("FE_WORK","~/v2/ankle/boot"))+f"/fields_{which}.npz"; src=[os.path.join(os.path.expanduser("~/v2/out"),q) for q in(os.listdir(os.path.expanduser("~/v2/out")) if os.path.isdir(os.path.expanduser("~/v2/out")) else []) if q.endswith(".npz")]
    if not(os.path.exists(f) and (os.environ.get("BOOT_FIELDS")=="keep" or os.path.getmtime(f)>max(map(os.path.getmtime,src)))): F=fields(which); np.savez_compressed(f,**{k+":"+n:v for k,q in F.items() for n,v in(("o",q[0]),("h",q[1]),("D",q[2].astype("f4")),("n",np.array(sorted(q[3]))))})
    Z=np.load(f); return {k[:-2]:(Z[k],float(Z[k[:-1]+"h"]),Z[k[:-1]+"D"].astype(float),set(Z[k[:-1]+"n"])) for k in Z if k.endswith(":o")},pose
def fields(which,h=.4):
    """fields of distance of everything near the boot, one for each way of moving; from the drawn solids, every kind but rubber and the discs' stack in motion"""
    a=sys.argv; sys.argv=["x"]; f=H+"ankle_sweep.py"; g={"__name__":"sweep"}; exec(open(f).read().split("def one(a)")[0].replace("__file__",repr(f)),g); sys.argv=a; import manifold3d as m3; from scipy.ndimage import distance_transform_edt as edt
    lo,hi=((-72,-2,70),(-24,36,152)) if which=="back" else ((8,-2,66),(50,36,152)); out={}; n=[int(ceil((b-a)/h))+1 for a,b in zip(lo,hi)]; names={}
    for i,p in enumerate(g["P"]):
        if p[0].startswith("covers/boot") or p[0]=="tool": continue
        if (p[3].min(0)>np.array(hi)+12).any() or (p[3].max(0)<np.array(lo)-12).any(): continue
        q=g["solid"](i,None)
        if q is None: say("  not a closed solid, left out:",p[0]); continue
        k=p[1] if g["rk"][i] else "still"
        if k=="spring": k="still"                                           # sleeve and discs: as drawn at 0 degrees
        out.setdefault(k,[]).append(q); names.setdefault(k,set()).add(p[0])
    F={}
    for k,qs in out.items():
        lo_=np.array(lo,float); n_=n; U=m3.Manifold.batch_boolean(qs,m3.OpType.Add) if len(qs)>1 else qs[0]; V=np.zeros([m*2-1 for m in n_],bool); hh=h/2; ys=lo_[1]+hh*np.arange(V.shape[1]); xs=lo_[0]+hh*np.arange(V.shape[0])
        for kz in range(V.shape[2]):
            pol=U.slice(float(lo_[2]+hh*kz)+1e-4).to_polygons()
            if not len(pol): continue
            c=np.zeros(V.shape[:2],np.int32)
            for P_ in pol:
                P_=np.asarray(P_); Q_=np.roll(P_,-1,0)
                for (x0,y0),(x1,y1) in zip(P_,Q_):
                    if y0==y1: continue
                    a_,b_=sorted((y0,y1)); j0=int(np.searchsorted(ys,a_)); j1=int(np.searchsorted(ys,b_))
                    for j in range(j0,j1): xi=x0+(ys[j]-y0)/(y1-y0)*(x1-x0); c[int(np.searchsorted(xs,xi)):,j]+=1 if y1>y0 else -1
            V[:,:,kz]=c!=0
        if V.any(): D=(edt(~V)-edt(V))*hh; D=D-np.sign(D)*hh/2; F[k]=(lo_,h,D[::2,::2,::2].astype(float),names[k])
    say("  neighbours:",{k:len(v[3]) for k,v in F.items()}); return F
# ------------------------------------------------------------------ the run
PATH=[0,5,10,15,20,15,10,5,0,-5,-10,-15,-20,-15,-10,-5,0]
PATH=[int(a) for a in opt("--path","").split(",")] if opt("--path","") else PATH                # --path 0,-10,-20,0
def run(which,h=1.,nl=3,per=9000,path=PATH,shape=None):
    t0=time.time(); X4,S,ns=wall(which,h,nl,shape); sh=X4.shape[:3]; X=X4.reshape(-1,3); E=right(X,bricks(sh)); b=Body(X,E); say(f"{which}: {sh[0]-1} x {sh[1]-1} x {sh[2]-1} bricks, wall {X[:,2].min():.1f} to {X[:,2].max():.1f}, volume of the half {b.W.sum():.0f} mm3")
    q=opt("--ring","")                                                      # --ring z,half height,times stiffer: a hoop moulded into the wall
    if q: z_,w_,k_=eval("("+q+")"); c=X[E].mean(1); b.sc[abs(c[:,2]-z_)<w_]=k_; b.weigh(); say(f"  hoop at z {z_}: {int((b.sc>1).sum())} bricks {k_} times stiffer")
    F,pose=neighbours(which); I=np.arange(len(X)).reshape(sh); hem=np.unique(I[:,X4[0,:,0,2]>=141.5]); lowr=I[:,0]; g_=(X[lowr[:,1],0]<-40.5) if which=="back" else (X[lowr[:,1],0]>17.7); clip=np.unique(lowr[g_]); sym=I[0].ravel()
    sf=np.r_[I[:,:,0].ravel(),I[:,:,-1].ravel()]; face=np.r_[np.zeros(sh[0]*sh[1]),np.ones(sh[0]*sh[1])].astype(np.int64); M=X4[:,:,nl//2]; ds=np.r_[0,np.cumsum(np.linalg.norm(np.diff(M,axis=0),axis=2).mean(1))]; dt=np.concatenate([np.zeros((sh[0],1)),np.cumsum(np.linalg.norm(np.diff(M,axis=1),axis=2),axis=1)],1); SS=np.stack([np.repeat(ds[:,None],sh[1],1),dt],-1).reshape(-1,2); SS=np.r_[SS,SS]
    def normals(x):
        o=[]
        for l,s in((0,1.),(-1,-1.)): q=x.reshape(*sh,3)[:,:,l]; a=np.gradient(q,axis=0); c=np.gradient(q,axis=1); n=np.cross(a,c); o.append((n*s,np.linalg.norm(n,axis=2)))
        N=np.concatenate([(n/a[...,None]).reshape(-1,3) for n,a in o]); return N,np.concatenate([a.ravel() for _,a in o])
    N,A=normals(X); out_=X4[:,:,0]-X4[:,:,-1]; flip=np.sign((N[:len(N)//2].reshape(sh[0],sh[1],3)*out_).sum()); N=N*flip; b.m[sf]+=2*6.*A; x=X.copy(); v=np.zeros_like(x); k=6.; d0={}; g=np.zeros((len(sf),4)); pr=np.zeros((400000,2),np.int64); np_=0; res=[]; shapes=[]
    P0={kk:pose(kk,0.,1.,"none") if kk!="still" else None for kk in F}
    for kk,(o,hh,D,_) in F.items(): field(X[sf],o,hh,D,g); d0[kk]=np.minimum(g[:,0],0.)*1.; say(f"  drawn into {kk}: {int((g[:,0]<-.2).sum())} surface nodes deeper than 0.2, deepest {-g[:,0].min():.2f}")
    turn=lambda a,p:(p-[0,0,92.])@np.array([[cos(a),0,sin(a)],[0,1,0],[-sin(a),0,cos(a)]])+[0,0,92.]                                          # toes up positive: x towards z
    ang=path[0]; al=2.5/per; it=0
    for tgt in path:
        n=per*max(1,abs(tgt-ang)//5) if tgt!=ang else 300
        for q in range(n+per//2):
            a=ang+(tgt-ang)*min(1,(q+1)/n); f=b.f(x); fc=np.zeros((len(sf),3)); tau=0.; push_={}
            if it%25==0: N,A=normals(x); N=N*flip; np_=pairs(x[sf],N,SS,face,1.6,pr)
            xs=x[sf]
            for kk,(o,hh,D,_) in F.items():
                T=pose(kk,float(a),1.,"none") if kk!="still" else None; y=xs if T is None else (xs-T[:,3])@T[:,:3]; field(y,o,hh,D,g); pen=np.minimum(g[:,0]-d0[kk],0.); w=(-pen*k*A)[:,None]*g[:,1:]; w=w if T is None else w@T[:,:3].T; fc+=w; push_[kk]=w
            sp=selfpush(xs,N,pr,np_,k,A,fc); np.add.at(f,sf,fc)
            r=f.copy(); v=v*(1-al)+f/b.m[:,None]; v[sym,1]=0; v[hem]=0; v[clip]=0; x=x+v; x[clip]=turn(radians(a),X[clip]); x[sym,1]=X[sym,1]; it+=1
            if b.st.any() or not np.isfinite(x[0,0]): say("  broken at",a); return res,shapes,X4,S
        ang=tgt; lam=stretch(x,E,b.G); mom=lambda p,f_:float((p[:,2]-92)@f_[:,0]-p[:,0]@f_[:,2]); tq=-2*(mom(x[clip],-r[clip])+sum(mom(xs,w) for kk,w in push_.items() if kk=="foot"))/1e3
        hf=2*r[hem].sum(0); res.append(dict(angle=tgt,torque_Nm=round(tq,3),stretch_max=round(float(lam.max()),2),stretch_99=round(float(np.quantile(lam,.99)),2),hem_pull_N=[round(-float(hf[0]),1),round(-float(hf[2]),1)],touch_N={kk:round(2*float(np.linalg.norm(w,axis=1).sum()),1) for kk,w in push_.items()},self_N=round(2*sp,1),rest_N=round(float(np.abs(np.delete(r,np.r_[hem,clip,sym],0)).sum()/max(1e-9,np.abs(b.fe).sum())),5))); shapes.append(x.reshape(X4.shape).astype("f4")); say(" ",res[-1],f"{time.time()-t0:.0f} s")
    return res,shapes,X4,S
def test():
    n=(5,5,21); X=np.stack(np.meshgrid(*[np.linspace(0,l,m) for l,m in zip((2.,2.,20.),n)],indexing="ij"),-1).reshape(-1,3); E=right(X,bricks(n)); b=Body(X,E); x=X.copy(); v=np.zeros_like(x); lo=X[:,2]<1e-9; hi=X[:,2]>20-1e-9; u=10.
    for q in range(30000):
        f=b.f(x); r=f.copy(); f[lo,2]=f[hi,2]=0; v=v*.998+f/b.m[:,None]; v[(X[:,0]==0),0]=0; v[X[:,1]==0,1]=0; x=x+v; x[hi,2]=20+u*min(1,q/10000)
    l=1.5; F=-r[hi,2].sum(); say(f"TEST bar pulled to 1.5: {F:.4f} N, formula for rubber that keeps its volume {MU*(l-l**-2)*4:.4f} N")
    wavy()
def wavy():
    """a strip with two of the boot's folds, 4 wide, side planes held flat, one end pushed 6 mm towards the other, against CalculiX with twenty-node bricks"""
    import subprocess
    def grid(nx,nz,ny,quad):
        s=2 if quad else 1; z=np.linspace(0,17,nz*s+1); o=np.linspace(0,1.3,nx*s+1); y=np.linspace(0,4,ny*s+1); X=np.zeros((len(z),len(o),len(y),3)); X[...,2]=z[:,None,None]; X[...,1]=y[None,None,:]; X[...,0]=(-2.6*(.5-.5*np.cos(2*pi*2*z/17)))[:,None,None]-o[None,:,None]; return X
    got={}
    for nl,nz in((2,28),(3,42),(4,56)):
        X4=grid(nl,nz,4,False); X=X4.reshape(-1,3); E=right(X,bricks(X4.shape[:3])); b=Body(X,E); x=X.copy(); v=np.zeros_like(x); lo=X[:,2]<1e-9; hi=X[:,2]>17-1e-9; sd=(X[:,1]<1e-9)|(X[:,1]>4-1e-9); c=[]
        for sgn in(-1,1):
            x=X.copy(); v[:]=0
            for u in(3,6):
                for q in range(40000): f=b.f(x); r=f.copy(); f[lo]=f[hi]=0; v=v*.9985+f/b.m[:,None]; v[sd,1]=0; x=x+v; x[hi,2]=17+sgn*(u-3+3*min(1,q/20000))
                c.append(round(-float(r[hi,2].sum()),4))
        got[f"{nl} through the wall"]=c
    X4=grid(3,40,2,True); n=X4.shape[:3]; X=X4.reshape(-1,3); I=np.arange(len(X)).reshape(n); C=[]
    for i in range(0,n[0]-1,2):
        for j in range(0,n[1]-1,2):
            for k in range(0,n[2]-1,2): g=lambda a,b_,c:I[i+a,j+b_,k+c]; C.append([g(*p) for p in((0,0,0),(2,0,0),(2,2,0),(0,2,0),(0,0,2),(2,0,2),(2,2,2),(0,2,2),(1,0,0),(2,1,0),(1,2,0),(0,1,0),(1,0,2),(2,1,2),(1,2,2),(0,1,2),(0,0,1),(2,0,1),(2,2,1),(0,2,1))])
    C=np.array(C); d=X[C]; vol=np.einsum("ei,ei->e",np.cross(d[:,1]-d[:,0],d[:,3]-d[:,0]),d[:,4]-d[:,0]).mean()
    if vol<0: C=C[:,[4,5,6,7,0,1,2,3,12,13,14,15,8,9,10,11,16,17,18,19]]
    us=np.unique(C); W=os.path.expanduser(os.environ.get("FE_WORK","~/v2/ankle/boot")); os.makedirs(W,exist_ok=True); cc=[]
    for sgn in(-1,1):
        w=open(W+"/wavy.inp","w"); w.write("*NODE,NSET=ALL\n"+"".join(f"{i+1},{X[i,0]:.8f},{X[i,1]:.8f},{X[i,2]:.8f}\n" for i in us)+"*ELEMENT,TYPE=C3D20R,ELSET=S\n"+"".join(f"{e+1},"+",".join(map(str,q[:15]+1))+",\n"+",".join(map(str,q[15:]+1))+"\n" for e,q in enumerate(C)))
        for nm,s in(("LO",X[:,2]<1e-9),("HI",X[:,2]>17-1e-9),("SD",(X[:,1]<1e-9)|(X[:,1]>4-1e-9))): w.write(f"*NSET,NSET={nm}\n"+"".join(f"{i+1},\n" for i in us if s[i]))
        w.write(f"*MATERIAL,NAME=R\n*HYPERELASTIC,NEO HOOKE\n{MU/2},{2/KB}\n*SOLID SECTION,ELSET=S,MATERIAL=R\n*BOUNDARY\nLO,1,3\nSD,2,2\nHI,1,2\n"+"".join(f"*STEP,NLGEOM,INC=300\n*STATIC\n.05,1.,1e-6,.1\n*BOUNDARY\nHI,3,3,{sgn*u}\n*NODE PRINT,NSET=HI,TOTALS=ONLY,FREQUENCY=999\nRF\n*END STEP\n" for u in(3.,6.))); w.close()
        subprocess.run(["ccx","wavy"],cwd=W,stdout=open(W+"/wavy.log","w"),env={**os.environ,"OMP_NUM_THREADS":str(NT)}); t=open(W+"/wavy.dat").read().split("\n"); cc+=[round(float(l.split()[2]),4) for l in t if len(l.split())==3 and not l.strip().startswith("total")]
    say("TEST wavy strip, N at 3 and 6 mm pushed together, 3 and 6 mm pulled apart"); [say(f"  this solver, {k}: {c}") for k,c in got.items()]; say(f"  CalculiX, three twenty-node bricks through the wall: {cc}"); return got,cc
if __name__=="__main__":
    if "--test" in sys.argv: test(); sys.exit()
    o=opt("-o","boot"); w=[a for a in sys.argv[1:] if a in("back","front")] or ["back","front"]; J=dict(assumed=dict(shear_modulus_MPa=MU,bulk_MPa=KB,hardness="silicone 35 Shore A"),made_by="analysis/leg2/boot.py"); Z={}; h=opt("--h",1.)
    for q in w: r,s,X4,S=run(q,h,3,opt("--per",9000),shape=opt("--shape","") or None); J[q]=r; Z[q+":rest"]=X4.astype("f4"); Z[q+":x"]=np.array(s); Z[q+":angle"]=np.array([e["angle"] for e in r])
    json.dump(J,open(H+o+".json","w"),indent=1); np.savez_compressed(H+o+"_shapes.npz",**Z)
