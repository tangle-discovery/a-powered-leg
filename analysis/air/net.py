"""Lattice Boltzmann on the air cells only, on one graphics card. Sums, equilibrium and collision (KBC, D3Q27) are XLB 0.3.2 (Autodesk, Apache 2.0) on Warp 1.19; neighbour table, a stop that puts a run-away cell back to rest and is counted, walls where the true
surface cuts each link (Bouzidi, linear), room pressure where the grid ends (air that comes in from the still room arrives at p = -rho u2/2, in equilibrium; the last cell is fully damped), fan and filter forces and the carried heat (seven directions, first moment kept only, fully damped where it would leave the range from room 0 to wall 1) are ours.
   python net.py chan <cells across> <slope> <Re>     flat channel laid slanting through the grid: friction f Re = 96, Nu = 7.541 far down (exact, laminar)"""
import sys,os,json,time; import numpy as np, warp as wp, xlb
from xlb.compute_backend import ComputeBackend as CB; from xlb.precision_policy import PrecisionPolicy as PP
from xlb.operator.collision import KBC; from xlb.operator.equilibrium import QuadraticEquilibrium; from xlb.operator.macroscopic import Macroscopic
import xlb.velocity_set as V
Q=27; LIM_=float(os.environ.get('LIM','0.02')); HALF_=int(os.environ.get('HALF','0'))
class Net:
    def __init__(s,kind,nu,al,hot,zone=None,axis=(),drag=0.,G=(0,0,0),cut=None,uin=None,loop=False,lift=(0,0,0),sink=(0,0,0)):
        """kind: 0 air, 1..250 walls, 255 left out (there the room begins: pressure 0, air of temperature 0). hot: for each carried heat {wall kind: temperature}; other walls pass no heat.
        cut(c, X): for the link from cells X (n x 3) towards their neighbour at -c: where the true surface cuts it, as a share of its length (1 or more: nowhere), and the wall's kind there
        zone: 0 none, 1.. fans, blowing along axis[i], 200 filter with a force -drag u, 201 last cell where air comes in at the speed uin gives (one vector a cell of the grid)
        loop: the last axis closes on itself. lift: force per degree of the first heat. sink: heat taken from all carried heats per speed (the even rise of temperature along a passage)"""
        wp.init(); pp=PP.FP32FP32; vs=V.D3Q27(precision_policy=pp,compute_backend=CB.WARP); xlb.init(velocity_set=vs,default_backend=CB.WARP,default_precision_policy=pp)
        eq,ma,co=QuadraticEquilibrium().warp_functional,Macroscopic().warp_functional,KBC().warp_functional; c=np.array(getattr(vs,"_c",vs.c)).reshape(3,Q); op=np.array([int(np.where((c.T==-c[:,l]).all(1))[0][0]) for l in range(Q)]); w=np.array([{0:8/27,1:2/27,2:1/54,3:1/216}[int(abs(c[:,l]).sum())] for l in range(Q)]); seven=[int(np.where(abs(c).sum(0)==0)[0][0])]+[int(l) for l in np.where(abs(c).sum(0)==1)[0]]; op7=[seven.index(op[l]) for l in seven]
        sh=kind.shape; air=kind==0; n=int(air.sum()); idx=np.full(sh,-1,np.int32); idx[air]=np.arange(n,dtype=np.int32); s.n,s.sh,s.air=n,sh,air
        k=np.pad(kind,1,constant_values=255)
        if loop: k[:,:,0],k[:,:,-1]=k[:,:,-2].copy(),k[:,:,1].copy()
        code=np.where(k==0,0,np.where(k==255,-1,-(k.astype(np.int32)+1))).astype(np.int32); code[1:-1,1:-1,1:-1][air]=idx[air]
        if loop: code[:,:,0],code[:,:,-1]=code[:,:,-2].copy(),code[:,:,1].copy()
        del idx,k; co_=[a.astype(np.int32) for a in np.nonzero(air)]; nb=np.empty((Q,n),np.int32)
        qw=np.full((Q,n),100,np.uint8); XX=np.stack(co_,1); s.thin=0
        for l in range(Q):
            t=code[co_[0]+1-c[0,l],co_[1]+1-c[1,l],co_[2]+1-c[2,l]]
            if cut is not None and l!=seven[0]:
                far,kd=cut(c[:,l],XX); hit=far<1.; s.thin+=int((hit&(t>=0)).sum()); t=np.where(hit&(t!=-1),-(kd.astype(np.int32)+1),t); qw[l]=np.where(hit,np.clip(np.round(far*200),2,200),100); del far,kd,hit
            nb[l]=t
        for l in range(Q): qw[l][nb[op[l]]<0]=100                 # walls on both sides, one cell apart: the plain wall in the middle of the link, which keeps every gram
        del XX; s.qw=wp.array(qw); del qw
        del code; s.nb=wp.array(nb); s.border=int((nb==-1).any(0).sum()); del nb; s.zone=wp.array((zone[air] if zone is not None else np.zeros(n)).astype(np.uint8)); s.H=len(hot); H=s.H; s.uin=wp.array(uin[air].astype(np.float32) if uin is not None else np.zeros((1,3),np.float32),dtype=wp.vec3)
        isf,Tw=np.zeros((H,256),np.int32),np.zeros((H,256),np.float32)
        for a,d in enumerate(hot):
            for b,t in d.items(): isf[a,b]=1; Tw[a,b]=t
        s.isf,s.Tw=wp.array(isf),wp.array(Tw); s.ax=wp.array(np.array(list(axis) or [(0,0,0)],np.float32),dtype=wp.vec3); s.dp=wp.zeros(max(len(axis),1),dtype=wp.float32); s.q=wp.zeros((H,256),dtype=wp.float64); s.fl=wp.zeros((256,2),dtype=wp.float64)
        vec=wp.types.vector(length=Q,dtype=wp.float32); C=wp.constant(wp.types.matrix((3,Q),dtype=wp.int32)(c.astype(np.int32).ravel().tolist())); O=wp.constant(wp.types.vector(length=Q,dtype=wp.int32)(op.tolist())); W=wp.constant(vec(w.tolist())); v7=wp.types.vector(length=7,dtype=wp.int32); S7=wp.constant(v7(seven)); O7=wp.constant(v7(op7)); w7=wp.constant(wp.types.vector(length=7,dtype=wp.float32)([.25]+[.125]*6)); om=1/(3*float(nu)+.5); oh=1/(4*float(al)+.5); D=float(drag); GG=wp.vec3(*map(float,G)); LIFT=wp.vec3(*map(float,lift)); SINK=wp.vec3(*map(float,sink)); lifts=int(any(lift)); sinks=int(any(sink)); h7=wp.types.vector(length=7,dtype=wp.float32)
        LIM=wp.constant(LIM_); HALF=wp.constant(HALF_)
        @wp.func
        def dirn(l:int): return wp.vec3(float(C[0,l]),float(C[1,l]),float(C[2,l]))
        @wp.kernel
        def step(f0:wp.array2d(dtype=wp.float32),f1:wp.array2d(dtype=wp.float32),g0:wp.array3d(dtype=wp.float32),g1:wp.array3d(dtype=wp.float32),nb:wp.array2d(dtype=wp.int32),qw:wp.array2d(dtype=wp.uint8),zone:wp.array(dtype=wp.uint8),uin:wp.array(dtype=wp.vec3),ax:wp.array(dtype=wp.vec3),dp:wp.array(dtype=wp.float32),isf:wp.array2d(dtype=wp.int32),Tw:wp.array2d(dtype=wp.float32),q:wp.array2d(dtype=wp.float64),fl:wp.array2d(dtype=wp.float64),mean:wp.array(dtype=wp.vec4),mT:wp.array2d(dtype=wp.float32),add:int,count:int):
            i=wp.tid(); f=vec(); own=vec(); edge=int(0)
            for l in range(27):
                own[l]=f0[l,i]
                if nb[l,i]==-1: edge=1
            r0,u0=ma(own); rm=eq(1.0,u0); ri=eq(1.0-1.5*wp.dot(u0,u0),u0); omi=wp.static(om)
            if zone[i]==wp.uint8(201): rm=eq(r0,uin[i]); ri=rm
            if edge==1: omi=1.0
            for l in range(27):
                p=nb[l,i]; a=own[O[l]]
                if p<-1:
                    cq=float(qw[l,i])/200.0; ff=nb[O[l],i]
                    if cq>0.5: a=own[O[l]]/(2.0*cq)+own[l]*(1.0-0.5/cq)
                    if cq<0.5 and ff>=0: a=2.0*cq*own[O[l]]+(1.0-2.0*cq)*f0[O[l],ff]
                if p>=0: a=f0[l,p]
                if p==-1:
                    a=rm[l]
                    if wp.dot(dirn(l),u0)>0.0: a=ri[l]
                f[l]=a
            rho,u=ma(f); z=int(zone[i]); dv=GG
            if wp.static(lifts)==1:
                T_=float(0.0)
                for b in range(7): T_+=g0[0,b,i]
                dv=dv+LIFT*T_
            if z>0 and z<200:
                dv=dv+ax[z-1]*(dp[z-1]/rho)
                if count==1: wp.atomic_add(fl,z,0,wp.float64(wp.dot(ax[z-1],u+0.5*dv)*rho)); wp.atomic_add(fl,z,1,wp.float64(1.0))
            if z==200: dv=dv-u*(D/rho)
            bad=int(0)
            if not (rho>0.7 and rho<1.3 and wp.length(u)<0.4): bad=1
            if bad==1:
                rho=1.0; u=u0
                if not (wp.length(u0)<0.4): u=wp.vec3(0.0,0.0,0.0)
                f=eq(rho,u); dv=wp.vec3(0.0,0.0,0.0)
                if count==1: wp.atomic_add(fl,255,0,wp.float64(1.0))
            fe=eq(rho,u); fh=co(f,fe,omi)+eq(rho,u+dv)-fe
            for l in range(27): f1[l,i]=fh[l]
            um=u+0.5*dv
            if add==1: mean[i]=mean[i]+wp.vec4(um[0],um[1],um[2],rho-1.0)
            for m in range(wp.static(H)):
                g=h7(); T=float(0.0); t0=float(0.0)
                if edge==1:
                    for b in range(7): t0+=g0[m,b,i]
                for b in range(7):
                    l=S7[b]; p=nb[l,i]; back=g0[m,O7[b],i]; a=back
                    if p>=0: a=g0[m,b,p]
                    if p==-1:
                        e=wp.dot(dirn(l),u0); a=0.0
                        if e<0.0: a=w7[b]*t0*(1.0+4.0*e)
                    if p<-1:
                        kd=-p-1
                        if isf[m,kd]==1 and edge==0:      # a cell at the room's border is mixed anew every step: a hot wall there would give off heat without end
                            cq=float(qw[l,i])/200.0; ff=nb[S7[O7[b]],i]; a=2.0*w7[b]*Tw[m,kd]-back
                            if HALF==1: cq=0.5
                            if cq>0.5: a=(w7[b]*Tw[m,kd]-0.5*back)/cq+g0[m,b,i]*(1.0-0.5/cq)
                            if cq<0.5 and ff>=0: a=2.0*w7[b]*Tw[m,kd]-2.0*cq*back-(1.0-2.0*cq)*g0[m,O7[b],ff]
                            if count==1: wp.atomic_add(q,m,kd,wp.float64(a-back))
                    g[b]=a; T+=a
                if not (T>-0.5 and T<1.5):
                    T=wp.clamp(T,0.0,1.0)
                    if not (T>=0.0): T=0.0
                    for b in range(7): g[b]=w7[b]*T
                    if count==1: wp.atomic_add(fl,255,1,wp.float64(1.0))
                qq=wp.vec3(0.0,0.0,0.0)
                for b in range(7): qq+=dirn(S7[b])*g[b]
                qq=qq-um*T; ohi=wp.static(oh)
                if wp.static(sinks)==1: T=T-wp.dot(SINK,um)
                if T<-LIM or T>1.0+LIM or edge==1: ohi=1.0
                for b in range(7): cb=dirn(S7[b]); g1[m,b,i]=w7[b]*(T+4.0*T*wp.dot(cb,um)+(1.0-ohi)*4.0*wp.dot(cb,qq))
                if add==1: mT[m,i]=mT[m,i]+T
        @wp.kernel
        def start(f:wp.array2d(dtype=wp.float32),g:wp.array3d(dtype=wp.float32),x:wp.array(dtype=wp.vec4),T:wp.array2d(dtype=wp.float32)):
            i=wp.tid(); y=x[i]; u=wp.vec3(y[0],y[1],y[2]); a=eq(1.0+y[3],u)
            for l in range(27): f[l,i]=a[l]
            for m in range(wp.static(H)):
                for b in range(7): g[m,b,i]=w7[b]*T[m,i]*(1.0+4.0*wp.dot(dirn(S7[b]),u))
        s._step,s._start=step,start; s.f=[wp.zeros((Q,n),dtype=wp.float32) for _ in "ab"]; s.g=[wp.zeros((max(H,1),7,n),dtype=wp.float32) for _ in "ab"]; s.t=0; s.clear(); s.begin(np.zeros((n,4),np.float32),np.zeros((max(H,1),n),np.float32))
    def begin(s,uvwr,T): wp.launch(s._start,dim=s.n,inputs=[s.f[0],s.g[0],wp.array(uvwr.astype(np.float32),dtype=wp.vec4),wp.array(T.astype(np.float32))])
    def clear(s): s.mean=wp.zeros(s.n,dtype=wp.vec4); s.mT=wp.zeros((max(s.H,1),s.n),dtype=wp.float32); s.nm=0
    def go(s,n,add=0):
        """n steps; every add-th goes into the mean. Returns heat given by each wall kind and the mean speed in each fan, both means over every 25th step"""
        s.q.zero_(); s.fl.zero_(); J=len(range(n-1,-1,-25))
        for i in range(n):
            a=int(add>0 and i%add==0); s.nm+=a; wp.launch(s._step,dim=s.n,inputs=[s.f[0],s.f[1],s.g[0],s.g[1],s.nb,s.qw,s.zone,s.uin,s.ax,s.dp,s.isf,s.Tw,s.q,s.fl,s.mean,s.mT,a,int((n-1-i)%25==0)]); s.f.reverse(); s.g.reverse()
        s.t+=n; x=s.fl.numpy(); s.saved=x[255]/J; return s.q.numpy()/J,x[1:1+s.ax.shape[0],0]/np.maximum(x[1:1+s.ax.shape[0],1],1)
    def field(s): return s.mean.numpy()/s.nm,s.mT.numpy()/s.nm
def chan(N,sl,Re,long=30,u=.06,true=1):
    L=int(long*2*N); nx=L; ny=int(N*(1+sl*sl)**.5+sl*L)+4; X,Y=np.meshgrid(np.arange(nx)+.5,np.arange(ny)+.5,indexing="ij"); v=Y-2-sl*X; k2=np.where((v>=0)&(v<N*(1+sl*sl)**.5),0,1).astype(np.uint8); k=np.repeat(k2[:,:,None],5,2); k[:,:,0]=k[:,:,-1]=2
    # side walls would brake the flow, so they are 60 deep instead of 3 and only the middle is read
    k=np.repeat(k2[:,:,None],6*N,2); k[:,:,0]=k[:,:,-1]=2
    def cutc(e,x):
        v0=(x[:,1]+.5)-2-sl*(x[:,0]+.5); dv=-(e[1]-sl*e[0]); H=N*(1+sl*sl)**.5; far=np.full(len(x),9.); kd=np.ones(len(x),np.uint8)
        if dv<0: far=v0/-dv
        if dv>0: far=(H-v0)/dv
        if e[2]: t=np.where(e[2]>0,x[:,2]+.5-1,6*N-1-x[:,2]-.5); kd[t<far]=2; far=np.minimum(far,t)
        return far,kd
    c=1/(1+sl*sl)**.5; nu=u*2*N/Re; H_=N*(1+sl*sl)**.5; al=nu/.71; G=12*nu*u/N**2; A=Net(k,nu,al,[{1:1.}],G=(G*c,G*sl*c,0),cut=cutc if true else None); m=np.zeros((A.n,4)); m[:,0]=u*c; m[:,1]=u*sl*c; A.begin(m,np.zeros((1,A.n))); tr=int(L/u); A.go(3*tr); A.go(2*tr,add=20); F,T=A.field(); U=np.zeros(k.shape+(5,),np.float32); U[A.air]=np.c_[F,T[0]]; mid=U[:,:,3*N-2:3*N+2].mean(2); fx=mid[...,0].sum(1); b=(mid[...,0]*mid[...,4]).sum(1)/fx; ub=fx.mean()/(N/c)/c; x=(np.arange(nx)+.5)/c
    i,j=int(.6*nx),int(.9*nx); p=np.array([mid[a,k2[a]==0,3].mean() for a in range(nx)])/3; dpdx=G-np.polyfit(x[i:j],p[i:j],1)[0]; fRe=dpdx*2*(2*N)/ub**2*(ub*2*N/nu); w=(b>.8)&(b<.96)&(np.arange(nx)>.05*Re*.71*2*N); s=-np.polyfit(x[w],np.log(1-b[w]),1)[0]; Nu=s*ub*N/2*(2*N)/al
    print(json.dumps(dict(case="chan",N=N,slope=sl,Re=round(ub*2*N/nu),fRe=round(fRe,2),miss_f=round(100*(fRe/96-1),2),Nu=round(Nu,3),miss_Nu=round(100*(Nu/7.541-1),2),ends=[round(float(b[2]),3),round(float(b[-3]),3)],cells=A.n)),flush=True)
TUBE=[(175,6.0,6.8),(200,6.17,6.91),(240,6.26,6.91),(273,6.53,6.96)]
def clean(**d): return {k:(v.item() if hasattr(v,"item") else v) for k,v in d.items()}
def tube(N,Ra,Re=300.,u=.05,Pr=.71):
    """a measurement of heat: water pushed up an evenly heated upright tube, far from its inlet (Hallman 1961, NASA TN D-1104, https://ntrs.nasa.gov/citations/19980235517, fig. 9, lowest and highest point near this Ra read by eye). Smooth tube, water, same Rayleigh number; in settled flow neither Pr nor Re counts. N cells across, round wall cut truly, the tube closes on itself along its axis"""
    n=N+5; c=n/2+.13; X=np.arange(n)+.5; rr=np.hypot(X[:,None]-c,X[None]-c); k=np.repeat(np.where(rr<N/2,0,1).astype(np.uint8)[:,:,None],max(6,N//2),2)
    def cut(e,x):
        p=x[:,:2]+.5-c; d=-np.array(e[:2],float); a=(d*d).sum()
        if a==0: return np.full(len(x),9.),np.ones(len(x),np.uint8)
        b=(p*d).sum(1); return (-b+np.sqrt(np.maximum(b*b-a*((p*p).sum(1)-N*N/4),0)))/a,np.ones(len(x),np.uint8)
    nu=u*N/Re; al=nu/Pr; A_=.5*4*6.2*al/(u*N*N); B=Ra*16*nu*al/(A_*N**4); A=Net(k,nu,al,[{1:1.}],zone=np.ones(k.shape,np.uint8),axis=[(0,0,1)],cut=cut,loop=True,lift=(0,0,B),sink=(0,0,A_)); R=np.repeat(rr[:,:,None],k.shape[2],2)[A.air]; m=np.zeros((A.n,4),np.float32); m[:,2]=2*u*(1-4*R**2/N**2); A.begin(m,np.full((1,A.n),.6)); T=int(1.5*N*N/nu); J=300; b=max(20,T//J); p=0.; I=0.; k1=.1*u/b/u
    for i in range(J): A.dp.assign(np.array([p],np.float32)); _,v=A.go(b); e=u-v[0]; I+=.02*e/b; p=.3*e/b+I
    A.clear(); A.go(T//10,add=20); F,H=A.field(); w=F[:,2]; ub=w.sum()/(np.pi*N*N/4*k.shape[2]); dT=1-(w*H[0]).sum()/w.sum(); Nu=A_*ub*N*N/(4*al*dT); lo,hi=(float(np.interp(Ra,[t[0] for t in TUBE],[t[j] for t in TUBE])) for j in(1,2)); th=1.4*Ra**.28
    print(json.dumps(clean(case="tube",N=N,Ra=Ra,Re=round(float(ub*N/nu)),speed_held=round(float(v[0]/u),4),Nu=round(float(Nu),3),measured=[round(lo,2),round(hi,2)],inside=bool(lo<=Nu<=hi),miss_to_middle=round(100*(Nu/((lo+hi)/2)-1),1),miss_to_his_theory=round(100*(Nu/th-1),1),fRe_should_64=round(float((p+B*H[0].mean())*w.size/(np.pi*N*N/4*k.shape[2])*2*N*N/(ub*nu)),2) if Ra<1 else None,axis_speed=round(float(w[R<1.5].mean()/ub),3),put_back=A.saved.tolist())),flush=True)
MEASURED={100:2.95,150:3.9,300:6.6,389:8.6,450:9.5,500:10.1,600:11.4,700:12.9,800:14.3}      # Armaly, Durst, Pereira, Schonung 1983, laser: read by eye, to 0.15, off figure 1 of NASA TM 85851, https://ntrs.nasa.gov/citations/19840004346
def step(N,Re,wide=36.7,u=.06):
    """sudden widening of a flat duct, a measurement: inlet N cells high, step 0.94 of it (the paper's), duct 36.7 steps wide with its side walls (from memory: 180 mm); Re on mean speed and twice the inlet's height. Where does the flow touch down again, in step heights?"""
    st=.94*N; up,dn=int(4*N),int(26*st); nx=up+dn; ny=int(np.ceil(N+st))+4; nz=int(wide*st)+2; y0=2.3; Y=np.arange(ny)+.5-y0; X=np.arange(nx)+.5; air=(Y>0)[None]&(Y<N+st)[None]&((Y>st)[None]|(X>up)[:,None]); k=np.repeat(np.where(air,0,1).astype(np.uint8)[:,:,None],nz,2); k[:,:,0]=k[:,:,-1]=1
    def cut(e,x):
        P=[x[:,0]+.5,x[:,1]+.5-y0,x[:,2]+.5]; d=[-float(v) for v in e]; far=np.full(len(x),9.,np.float32)
        def hit(a,v,ok):
            if d[a]==0: return
            t=(v-P[a])/d[a]; m=(t>0)&(t<far); 
            if ok is not None: q=1-ok; w=P[q]+t*d[q]; m&=(w<up) if ok==1 else (w<st)
            far[m]=t[m]
        hit(1,0.,None); hit(1,N+st,None); hit(1,st,1); hit(0,float(up),0); hit(2,1.,None); hit(2,nz-1.,None); return far,np.ones(len(x),np.uint8)
    nu=u*2*N/Re; U=np.zeros(k.shape+(3,),np.float32); Z=np.arange(nz)+.5-1; W_=nz-2; par=np.where((Y>st)&(Y<N+st),6*(Y-st)*(N+st-Y)/N**2,0); side=1-np.cosh(12**.5*(Z-W_/2)/N)/np.cosh(12**.5*W_/2/N); U[:up,:,:,0]=u*par[None,:,None]*np.clip(side,0,1)[None,None]; zone=np.zeros(k.shape,np.uint8); zone[0]=201
    A=Net(k,nu,nu,[],zone=zone,cut=cut,uin=U); m=np.zeros((A.n,4),np.float32); q=np.repeat(np.repeat(U[:1],up,0),1,0); V_=np.zeros(k.shape,np.float32); V_[:up]=U[:1,:,:,0]; yy=np.clip(Y/(N+st),0,1); V_[up:]=(u*N/(N+st)*6*yy*(1-yy))[None,:,None]*np.clip(side,0,1)[None,None]; m[:,0]=V_[A.air]; A.begin(m,np.zeros((1,A.n))); T=int(nx/u); last=0; j=int(np.where(Y>0)[0][0]); mid=nz//2
    for i in range(30):
        A.clear(); A.go(T//2,add=50); F,_=A.field(); w=np.zeros(k.shape,np.float32); w[A.air]=F[:,0]; v=w[up:,:,mid-2:mid+2].mean(2); a,b=v[:,j]/Y[j],v[:,j+1]/Y[j+1]; g=(a*Y[j+1]-b*Y[j])/(Y[j+1]-Y[j]); n=np.where((g[1:]>0)&(g[:-1]<=0)&(np.arange(len(g)-1)>st*.7))[0]; xr=(n[0]+.5+g[n[0]]/(g[n[0]]-g[n[0]+1]))/st if len(n) else -1.
        if i>5 and abs(xr-last)<.01*xr*.3: break
        last=xr
    f=w[up//2,:,:].sum(); ub=f/(N*W_); ref=MEASURED.get(int(Re)); print(json.dumps(dict(case="step",N=N,Re=round(float(ub*2*N/nu)),mean_speed_in=round(float(ub/u),3),touch_down=round(float(xr),2),measured=ref,miss=round(100*(xr/ref-1),1) if ref else None,passes=(i+1)/2,cells=A.n,put_back=A.saved.tolist())),flush=True)
if __name__=="__main__": a=sys.argv; step(int(a[2]),float(a[3])) if a[1]=="step" else tube(int(a[2]),float(a[3])) if a[1]=="tube" else chan(int(a[2]),float(a[3]),float(a[4]),true=int(a[5]) if len(a)>5 else 1)
