"""Outside air on a graphics card: lattice Boltzmann. Streaming, sums, equilibrium and collision (KBC, D3Q27) are XLB 0.3.2 (Autodesk, Apache 2.0) on Warp 1.19;
walls half way between cells, heat (second D3Q27 set, first moment kept only), buoyancy (Boussinesq), stream and outlet are ours, because the package has no heat and no body across a periodic edge.
   python card.py box <N> <Ra> <plane xy|xz|yz>             hot and cold side wall, up = second letter. de Vahl Davis 1983: Nu 2.243 at 1e4, 4.519 at 1e5
   python card.py lid <N> <Re> <plane>                      sliding lid, strongest back flow on the middle line
   python card.py cyl <D> <Re> <passes> <span/D> <U>        warm cylinder across a stream: heat, drag, beat"""
import sys,json,time; import numpy as np, warp as wp, xlb
from typing import Any
from xlb.compute_backend import ComputeBackend as CB; from xlb.precision_policy import PrecisionPolicy as PP
from xlb.operator.collision import KBC; from xlb.operator.equilibrium import QuadraticEquilibrium; from xlb.operator.macroscopic import Macroscopic; from xlb.operator.stream import Stream
import xlb.velocity_set as V
FLUID,WALL,IN,OUT=0,1,2,3   # kinds from WALL+3 on are walls too: 1, 4, 5, ...
class Air:
    def __init__(s,kind,walls,nu,al,g=(0,0,0),U=(0,0,0),T0=0.,sponge=0):
        """kind: cells; walls {kind: (velocity, temperature or None for no heat)}; g: beta g per degree; U: stream, inlet air has temperature 0"""
        wp.init(); pp=PP.FP32FP32; vs=V.D3Q27(precision_policy=pp,compute_backend=CB.WARP); xlb.init(velocity_set=vs,default_backend=CB.WARP,default_precision_policy=pp); s.sh=sh=kind.shape; Q=27
        st,eq,ma,co=Stream().warp_functional,QuadraticEquilibrium().warp_functional,Macroscopic().warp_functional,KBC().warp_functional; c=np.array(vs._c if hasattr(vs,"_c") else vs.c).reshape(3,Q); op=np.array([int(np.where((c.T==-c[:,l]).all(1))[0][0]) for l in range(Q)]); w=np.array([{0:8/27,1:2/27,2:1/54,3:1/216}[int(abs(c[:,l]).sum())] for l in range(Q)])
        vec=wp.types.vector(length=Q,dtype=wp.float32); C=wp.constant(wp.types.matrix((3,Q),dtype=wp.int32)(c.astype(np.int32).ravel().tolist())); O=wp.constant(wp.types.vector(length=Q,dtype=wp.int32)(op.tolist())); W=wp.constant(vec(w.tolist())); nx,ny,nz=sh; nk=max(walls,default=1)+1
        wu,wt,wi=np.zeros((nk,3),np.float32),np.zeros(nk,np.float32),np.zeros(nk,np.int32)
        for k,(u,t) in walls.items(): wu[k]=u; wi[k]=t is not None; wt[k]=t or 0.
        s.wu,s.wt,s.wi=wp.array(wu,dtype=wp.vec3),wp.array(wt),wp.array(wi); s.k=wp.array(kind.astype(np.uint8)); s.F=wp.zeros(nk,dtype=wp.vec3d); s.H=wp.zeros(nk,dtype=wp.float64); G=wp.vec3(*map(float,g)); UU=wp.vec3(*map(float,U)); lo=nx-sponge; sp=float(max(sponge,1)); nu,al=float(nu),float(al)
        @wp.kernel
        def step(f0:wp.array4d(dtype=wp.float32),f1:wp.array4d(dtype=wp.float32),g0:wp.array4d(dtype=wp.float32),g1:wp.array4d(dtype=wp.float32),K:wp.array3d(dtype=wp.uint8),wu:wp.array(dtype=wp.vec3),wt:wp.array(dtype=wp.float32),wi:wp.array(dtype=wp.int32),F:wp.array(dtype=wp.vec3d),H:wp.array(dtype=wp.float64),count:int):
            i,j,k=wp.tid(); me=int(K[i,j,k])
            if me==1 or me>3: return
            a=i
            if me==3: a=i-1
            x=wp.vec3i(a,j,k); f=st(f0,x); g=st(g0,x)
            for l in range(27):
                p,q,r=a-C[0,l],j-C[1,l],k-C[2,l]
                if p<0: p=nx-1
                if p>=nx: p=0
                if q<0: q=ny-1
                if q>=ny: q=0
                if r<0: r=nz-1
                if r>=nz: r=0
                n=int(K[p,q,r])
                if n==1 or n>3:
                    e=wp.vec3(float(C[0,l]),float(C[1,l]),float(C[2,l])); b=f0[O[l],a,j,k]; f[l]=b+6.0*W[l]*wp.dot(e,wu[n]); d=g0[O[l],a,j,k]; t=d
                    if wi[n]==1: t=2.0*W[l]*wt[n]-d
                    g[l]=t
                    if count==1 and me==0: wp.atomic_add(F,n,wp.vec3d(-e*(b+f[l]-2.0*W[l]))); wp.atomic_add(H,n,wp.float64(t-d))
            rho,u=ma(f); T=float(0.0)
            for l in range(27): T+=g[l]
            if me==2: u=UU; T=0.0; rho=1.0; f=eq(rho,u); g=eq(T,u)
            if me==3: fe=eq(rho,u); f=f-fe+eq(1.0,u); rho=1.0
            z=wp.clamp((float(i)-float(lo))/sp,0.0,1.0)*wp.static(1.0 if sponge else 0.0); om=1.0/(3.0*(nu+0.1*z*z)+0.5); oh=1.0/(3.0*(al+0.1*z*z)+0.5)
            fe=eq(rho,u); dv=G*T; um=u+0.5*dv; h=co(f,fe,om)+eq(rho,u+dv)-fe; ge=eq(T,um); qq=wp.vec3(0.0,0.0,0.0)
            for l in range(27): qq+=wp.vec3(float(C[0,l]),float(C[1,l]),float(C[2,l]))*(g[l]-ge[l])
            for l in range(27): f1[l,i,j,k]=h[l]; g1[l,i,j,k]=ge[l]+(1.0-oh)*3.0*W[l]*(float(C[0,l])*qq[0]+float(C[1,l])*qq[1]+float(C[2,l])*qq[2])
        @wp.kernel
        def start(f:wp.array4d(dtype=wp.float32),g:wp.array4d(dtype=wp.float32),T0:float,stir:float):
            i,j,k=wp.tid(); u=UU; u=u+wp.length(UU)*stir*wp.vec3(0.0,wp.sin(float(i)*0.13+float(k)*0.21),wp.sin(float(j)*0.17+float(i)*0.09)); a=eq(1.0,u); b=eq(T0,u)
            for l in range(27): f[l,i,j,k]=a[l]; g[l,i,j,k]=b[l]
        @wp.kernel
        def look(f:wp.array4d(dtype=wp.float32),g:wp.array4d(dtype=wp.float32),R:wp.array3d(dtype=wp.vec4)):
            i,j,k=wp.tid(); x=wp.vec3i(i,j,k); a=vec(); T=float(0.0)
            for l in range(27): a[l]=f[l,i,j,k]; T+=g[l,i,j,k]
            r,u=ma(a); R[i,j,k]=wp.vec4(u[0],u[1],u[2],T)
        s.step,s.look=step,look; s.f=[wp.zeros((Q,)+sh,dtype=wp.float32) for _ in "ab"]; s.g=[wp.zeros((Q,)+sh,dtype=wp.float32) for _ in "ab"]; wp.launch(start,dim=sh,inputs=[s.f[0],s.g[0],float(T0),.05]); s.n=0
    def go(s,n):
        """n steps; force and heat to the air at each wall kind, taken in the last step"""
        s.F.zero_(); s.H.zero_()
        for i in range(n): wp.launch(s.step,dim=s.sh,inputs=[s.f[0],s.f[1],s.g[0],s.g[1],s.k,s.wu,s.wt,s.wi,s.F,s.H,int(i==n-1)]); s.f.reverse(); s.g.reverse()
        s.n+=n; return s.F.numpy(),s.H.numpy()
    def see(s): R=wp.zeros(s.sh,dtype=wp.vec4); wp.launch(s.look,dim=s.sh,inputs=[s.f[0],s.g[0],R]); return R.numpy()
def square(N,plane):
    a,b,c=dict(xy=(0,1,2),xz=(0,2,1),yz=(1,2,0))[plane]; sh=[N+2]*3; sh[c]=4; k=np.zeros(sh,np.uint8); m=np.moveaxis(k,(a,b,c),(0,1,2)); m[:,0]=m[:,-1]=1; m[0]=4; m[-1]=5; return a,b,c,k,m
def box(N,Ra,plane):
    a,b,c,k,m=square(N,plane); Pr=.71; u=.1; nu=u*N*(Pr/Ra)**.5; al=nu/Pr; g=[0.]*3; g[b]=u*u/N; A=Air(k,{1:((0,0,0),None),4:((0,0,0),.5),5:((0,0,0),-.5)},nu,al,g); o=0.; every=int(2*N/u)
    for i in range(400):
        F,H=A.go(every); q=H[4]/(4*al); r=-H[5]/(4*al)
        if abs(q-o)<2e-5*abs(q) and i>10: break
        o=q
    ref={1e4:2.243,1e5:4.519}.get(Ra); print(json.dumps(dict(case="box",plane=plane,N=N,Ra=Ra,hot=round(q,4),cold=round(r,4),miss_percent=round(100*(q/ref-1),2) if ref else None,steps=A.n)),flush=True)
def lid(N,Re,plane):
    a,b,c,k,m=square(N,plane); m[0]=m[-1]=1; m[:,-1]=4; U=.05; u=[0.]*3; u[a]=U; A=Air(k,{1:((0,0,0),None),4:(u,None)},U*N/Re,U*N/Re); o=0.
    for i in range(60):
        A.go(int(N/U)); w=np.moveaxis(A.see()[...,a],(a,b,c),(0,1,2))[N//2:N//2+2,1:-1,1].mean(0).min()/U
        if abs(w-o)<1e-5: break
        o=w
    print(json.dumps(dict(case="lid",plane=plane,N=N,Re=Re,back=round(float(w),4),steps=A.n)),flush=True)
def cyl(D,Re,passes,span=1.5,U=.1,box=(9.5,7.),up=3.5,Pr=.71):
    sh=(int(box[0]*D),int(box[1]*D),max(4,int(span*D))); X,Y=np.meshgrid(np.arange(sh[0])+.5,np.arange(sh[1])+.5,indexing="ij"); cx,cy=up*D,sh[1]/2+.013*D; k2=np.where((X-cx)**2+(Y-cy)**2<D*D/4,4,0).astype(np.uint8); k2[0]=IN; k2[-1]=OUT; k2[:,0]=k2[:,-1]=IN; k=np.repeat(k2[:,:,None],sh[2],2); nu=U*D/Re; al=nu/Pr
    A=Air(k,{4:((0,0,0),1.)},nu,al,U=(U,0,0),sponge=D); T=D/U; e=max(1,int(T/25)); R=[]; t0=time.time(); M=0; nm=0
    while A.n<passes*T:
        F,H=A.go(e); R.append((A.n/T,*(F[4][:2]/(.5*U*U*D*sh[2])),H[4]/(np.pi*al*sh[2])))
        if not np.isfinite(R[-1]).all(): print("BLEW UP",A.n/T,flush=True); return
        if A.n>passes*T/2 and len(R)%25==0: M=M+A.see().mean(2); nm+=1
    wp.synchronize(); dt=time.time()-t0; R=np.array(R); h=R[len(R)//2:]; y=h[:,2]-h[:,2].mean(); s=np.abs(np.fft.rfft(y*np.hanning(len(y)),16*len(y))); st=np.fft.rfftfreq(16*len(y),h[1,0]-h[0,0])[s.argmax()]; M=M/max(nm,1); mid=M[:,int(cy),0]/U; i0=int(cx+D/2)+1; neg=np.where(mid[i0:i0+4*D]<0)[0]; b=np.array_split(h[:,3],5)
    np.savez_compressed("cyl_%d_%g.npz"%(D,Re),mean=M.astype(np.float32),D=D,U=U,centre=(cx,cy),run=R); print(json.dumps(dict(case="cyl",D=D,Re=Re,span=span,U=U,cells=int(np.prod(sh)),Nu=round(h[:,3].mean(),2),Nu_fifths=[round(float(v.mean()),2) for v in b],drag=round(h[:,1].mean(),3),side_rms=round(y.std(),3),beat=round(float(st),4),bubble_D=round(float((neg.max()+1)/D),2) if len(neg) else 0,wake_T=[round(float(M[min(int(cx+n*D),sh[0]-1),:,3].max()),3) for n in (1,2,3,5)],Mcells_s=round(np.prod(sh)*A.n/dt/1e6),minutes=round(dt/60,1))),flush=True)
if __name__=="__main__": a=sys.argv; {"box":lambda:box(int(a[2]),float(a[3]),a[4]),"lid":lambda:lid(int(a[2]),float(a[3]),a[4]),"cyl":lambda:cyl(int(a[2]),*map(float,a[3:]))}[a[1]]()
