"""The slot between one side frame and its plastic guard, blown through from below. Mesh written directly: rows follow the leg's outline, so cells stay square to the walls.
   python gap.py flat|duct <folder> key=value ...
fins   half a passage between the fins of the plate behind the drive stages
cloth  a slice of the trouser leg round the leg, air in at the ankle and out at the knee inside it
flat   the known case: two endless level-free plates 4 mm apart, settled flow at the start, one wall warm from there on, the other lets no heat through. Against flatref() below
duct   one side of the leg. entry=window (lowest window, z 243 to 291) or ankle (z 165 up). lps: litres a second for BOTH sides. lever=1: the brake lever's post in the left slot
Shape: widths along the skin from the covers' owner, height 4 mm, edge lips straight, panes flush in the upper windows; frame b5eba07, whose outer face is the outline itself (screw heads and caps within 0.12 mm: left out).
Left out: the way round the knee after z 467, leaks, the lips' roundings, the lever slot (taken as closed flush), rays from frame to guard. The guard lets no heat through: the heat found is on the low side for that"""
import sys,os,json; from math import *; import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.dont_write_bytecode=True; import case,air
G=4e-3; WID=np.array([(165,44.5),(205,48.6),(245,53.5),(267,56.3),(291,59.4),(310,61.3),(330,62.9),(350,64.),(370,64.5),(390,64.4),(410,63.5),(430,61.5),(450,59.2),(467,57.)])      # z, mm of skin; the first by carrying the line on
def poly(X,M,patch):
    """X (I+1,J+1,K+1,3) points, M (I,J,K) cells kept, patch(axis,side,i,j,k)->names: writes points, faces, owner, neighbour, boundary"""
    I,J,K=M.shape; cid=np.full(M.shape,-1); cid[M]=np.arange(M.sum()); P=np.arange((I+1)*(J+1)*(K+1)).reshape(I+1,J+1,K+1); inn=[];bnd={}
    def quad(ax,i,j,k):      # corner points of the lower face of cell i,j,k across axis ax, normal along +ax
        if ax==0: return np.c_[P[i,j,k],P[i,j+1,k],P[i,j+1,k+1],P[i,j,k+1]]
        if ax==1: return np.c_[P[i,j,k],P[i,j,k+1],P[i+1,j,k+1],P[i+1,j,k]]
        return np.c_[P[i,j,k],P[i+1,j,k],P[i+1,j+1,k],P[i,j+1,k]]
    for ax in range(3):
        pad=[(0,0)]*3; pad[ax]=(1,1); C=np.pad(cid,pad,constant_values=-1); s0=[slice(None)]*3; s1=list(s0); s0[ax]=slice(0,-1); s1[ax]=slice(1,None); lo,hi=C[tuple(s0)],C[tuple(s1)]; i,j,k=np.nonzero((lo>=0)&(hi>=0)); q=quad(ax,i,j,k); inn.append((lo[i,j,k],hi[i,j,k],q))
        for side in(0,1):
            i,j,k=np.nonzero((hi>=0)&(lo<0) if side==0 else (lo>=0)&(hi<0)); q=quad(ax,i,j,k); q=q[:,::-1] if side==0 else q; o=(hi if side==0 else lo)[i,j,k]; c=[i,j,k]; c[ax]=c[ax]-side; n=np.asarray(patch(ax,side,*c))
            for u in np.unique(n): bnd.setdefault(str(u),[]).append((o[n==u],q[n==u]))
    o,n,q=(np.concatenate([a[r] for a in inn]) for r in range(3)); s=np.lexsort((n,o)); o,n,q=o[s],n[s],q[s]; names=sorted(bnd); O=[o];Q=[q];B=[];at=len(o)
    for b in names: bo=np.concatenate([x[0] for x in bnd[b]]); bq=np.concatenate([x[1] for x in bnd[b]]); s=np.argsort(bo,kind="stable"); O.append(bo[s]);Q.append(bq[s]); B.append((b,len(bo),at)); at+=len(bo)
    O=np.concatenate(O);Q=np.concatenate(Q); used=np.unique(Q); new=np.full(P.size,-1); new[used]=np.arange(len(used)); return X.reshape(-1,3)[used],new[Q],O,n,B
def save(d,mesh,types):
    X,Q,O,N,B=mesh; p=d+"/constant/polyMesh/"; os.makedirs(p,exist_ok=True); hd=lambda c,o:f"FoamFile {{ version 2.0; format ascii; class {c}; location \"constant/polyMesh\"; object {o}; }}\n"
    with open(p+"points","w") as f: f.write(hd("vectorField","points")+f"{len(X)}\n(\n"); np.savetxt(f,X,fmt="(%.10g %.10g %.10g)"); f.write(")\n")
    with open(p+"faces","w") as f: f.write(hd("faceList","faces")+f"{len(Q)}\n(\n"); np.savetxt(f,Q,fmt="4(%d %d %d %d)"); f.write(")\n")
    for n,a in(("owner",O),("neighbour",N)):
        with open(p+n,"w") as f: f.write(hd("labelList",n)+f"{len(a)}\n(\n"); np.savetxt(f,a,fmt="%d"); f.write(")\n")
    open(p+"boundary","w").write(hd("polyBoundaryMesh","boundary")+f"{len(B)}\n(\n"+"".join(f"{b} {{ type {types.get(b,'wall')}; nFaces {n}; startFace {s}; }}\n" for b,n,s in B)+")\n")
def rows(n,r=2.5):
    """n heights over the slot, wall cells r times thinner than the middle ones"""
    t=np.linspace(-1,1,n+1); b=np.arccosh(sqrt(r)); y=np.tanh(b*t)/tanh(b); return (y+1)/2*G
def flatref(x,Re,Pr):
    """local Nu (on 2 x 4 mm) along the warm wall for settled flow between plates, one wall held warm, the other shut to heat: heat equation marched along the slot. Far down it must come to 4.861 (Shah and London's value, from memory)"""
    n=400; h=1/n; y=(np.arange(n)+.5)*h; u=6*y*(1-y); T=np.zeros(n); Dh=2.; L=[];X=[]; s=0.; ds=1e-6; from scipy.linalg import solve_banded      # lengths in slot heights; u dT/ds = (1/(Re/2 Pr)) T_yy ; use s*=s/(Re_g Pr)
    while s<max(x)/G/(Re/2*Pr)*1.02:
        a=ds/h/h; D=u+2*a*np.ones(n); D[0]=u[0]+3*a; D[-1]=u[-1]+a; up=np.full(n,-a); lo=np.full(n,-a); r=u*T; r[0]+=2*a; T=solve_banded((1,1),np.array([np.r_[0,up[:-1]],D,np.r_[lo[1:],0]]),r); s+=ds; Tb=(u*T).sum()*h; X.append(s); L.append((1-T[0])/(h/2)*Dh/(1-Tb)); ds=min(ds*1.02,1e-3)
    return np.interp(np.asarray(x)/G/(Re/2*Pr),X,L)
def fields(d,Tw,Ta,uin,n,end,co,hot,cold,sides=None,U0=None,maxdt=1e-3):
    walls=hot+cold; ty=sides or {}; wl="~("+"|".join(walls)+")"; case.dec(d,n); case.common(d,"laminar",end=end,dt=1e-6,co=co,avg=end*.5,maxdt=maxdt,write=end/4,nno=0)
    case.field(d,"U",case.DU,U0 or "(0 0 0)",{**ty,wl:"type noSlip;","inlet":uin,"outlet":"type pressureInletOutletVelocity; value uniform (0 0 0);"}); case.field(d,"T",case.DT,Ta,{**ty,**{k:f"type fixedValue; value uniform {Tw};" for k in hot},**{k:"type zeroGradient;" for k in cold},"inlet":f"type fixedValue; value uniform {Ta};","outlet":f"type inletOutlet; inletValue uniform {Ta}; value uniform {Ta};"})
    case.field(d,"p_rgh",case.DP,1e5,{**ty,wl:"type fixedFluxPressure; value uniform 1e5;","inlet":"type fixedFluxPressure; value uniform 1e5;","outlet":"type fixedValue; value uniform 1e5;"}); case.field(d,"p",case.DP,1e5,{**ty,"~(inlet|outlet|"+"|".join(walls)+")":"type calculated; value uniform 1e5;"})
    s=open(d+"/system/controlDict").read(); s=s.rstrip()[:-1]+f' pin {{ type surfaceFieldValue; libs (fieldFunctionObjects); fields (p p_rgh rho T); operation areaAverage; regionType patch; name inlet; writeFields no; writeControl timeStep; writeInterval 20; log no; }} out {{ $pin; name outlet; operation weightedAverage; weightField phi; fields (T p_rgh); }} }}\n'; open(d+"/system/controlDict","w").write(s)
def flat(d,cells=20,Re=1000.,L=.17,n=1,dT=4.,end=None,co=1.):
    Ta=303.15; rho=float(air.rho(Ta)); nu=float(air.mu(Ta))/rho; um=Re*nu/(2*G); K=int(cells); y=rows(K); J=round(L/G*K/2.5); z=np.linspace(0,L,J+1); X=np.stack(np.meshgrid([0,1e-3],z,y,indexing="ij"),-1)[...,[0,2,1]]*np.array([1,1,1.]); X=X[...,[0,1,2]]
    def pt(ax,sd,i,j,k): return np.where(ax==0,"thin",np.where(ax==1,"inlet" if sd==0 else "outlet","warm" if sd==0 else "shut"))+np.zeros(len(i),"U1")
    X=X*np.array([-1,1,1]); save(d,poly(X,np.ones((1,J,K),bool),pt),dict(thin="empty",inlet="patch",outlet="patch")); yc=(y[1:]+y[:-1])/2; prof=6*um*yc*(G-yc)/G**2; prof*=um/((prof*np.diff(y)).sum()/G)
    fields(d,Ta+dT,Ta,"type fixedValue; value nonuniform List<vector> "+f"{K}("+" ".join(f"(0 0 {v:.8g})" for v in prof)+");",n,end or 3*L/um,co,["warm"],["shut"],{"thin":"type empty;"},f"(0 0 {um})"); json.dump(dict(flat=1,cells=K,Re=Re,L=L,um=um,dT=dT,Ta=Ta,k=float(air.k(Ta+dT/2)),Pr=float(air.mu(Ta)*1007/air.k(Ta)),z=z.tolist(),end=end or 3*L/um),open(d+"/case.json","w"))
def duct(d,cells=14,lps=2.,entry="window",lever=0,n=8,Tw=50.,Ta=30.,end=None,co=1.,geo=""):
    sys.path.insert(0,geo or H+"/../../v2"); import layout as L; P=L.P; Tw+=273.15; Ta+=273.15; K=int(cells); hz=G*1e3/K*2.5; z0=240. if entry=="window" else 165.; z1=467.; J=round((z1-z0)/hz); z=np.linspace(z0,z1,J+1); I=round(62/hz)
    env=lambda q:np.array([[np.interp(a,range(701),[L.env(t)[m] for t in range(701)]) for m in range(3)] for a in q]); E=env(z); W=lambda x,e,dd:(e[...,2]+dd)*np.maximum(1e-9,1-np.minimum(1,np.abs(x-e[...,0])/(e[...,1]+dd))**P)**(1/P)
    B=[]                    # along x so that the skin between the lips has the given width, middle on the leg's axis line
    for q,e in zip(z,E):
        x=np.linspace(e[0],e[0]+.75*e[1],600); s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(W(x,e,0))))]; t=np.interp(q,*WID.T)/2; xs=np.interp(np.linspace(0,t,I//2+1),s,x)-e[0]; B.append(np.r_[-xs[:0:-1],xs]+e[0])
    B=np.array(B).T; I=B.shape[0]-1; y=rows(K)*1e3; dw=6.5; kw=max(4,round(dw/(hz*.7))) if entry=="window" else 0; dep=np.r_[np.linspace(-dw,0,kw+1)[:-1],y] if kw else y; X=np.zeros((I+1,J+1,len(dep),3))
    for k,dd in enumerate(dep): X[:,:,k,0]=B; X[:,:,k,2]=z; X[:,:,k,1]=W(B,E[None],0)+dd if dd<0 else W(B,E[None],dd)
    xc=(B[1:,1:]+B[:-1,1:]+B[1:,:-1]+B[:-1,:-1])/4; zc=np.broadcast_to((z[1:]+z[:-1])/2,xc.shape)
    def win(cx,cz,w,h,r): u=np.maximum(np.abs(xc-cx)-w/2+r,0); v=np.maximum(np.abs(zc-cz)-h/2+r,0); return (np.abs(xc-cx)<w/2)&(np.abs(zc-cz)<h/2)&(np.hypot(u,v)<r)
    rib=lambda cz:np.abs(-(xc+12)*sin(radians(52))+(zc-cz)*cos(radians(52)))<2.5; lo=win(-12,267,40,48,10)&~rib(267); pane=win(-12,345,40,48,10)&~rib(345)|win(-12,401,40,48,10)&~rib(401)|win(2,452,14,35,2)
    if entry!="window": pane=pane|lo
    M=np.ones((I,J,len(dep)-1),bool)
    if kw: M[:,:,:kw]=lo[:,:,None]
    post=(np.abs(xc-9)<7)&(np.abs(zc-450.5)<13.5) if lever else np.zeros_like(lo); M&=~post[:,:,None]
    def pt(ax,sd,i,j,k):
        i=np.clip(i,0,I-1);j=np.clip(j,0,J-1); below=k<kw
        if ax==2: return np.where(sd==1,"guard",np.where(below,"inlet",np.where(pane[i,j],"pane","frame")))
        nb=np.clip(i+(-1 if sd==0 else 1)*(ax==0),0,I-1),np.clip(j+(-1 if sd==0 else 1)*(ax==1),0,J-1); edge=((i==0)&(sd==0)|(i==I-1)&(sd==1)) if ax==0 else ((j==0)&(sd==0)|(j==J-1)&(sd==1)); o=np.where(edge,"lip","post"); 
        if ax==1 and sd==1: o=np.where(edge,"outlet",o)
        if ax==1 and sd==0 and entry!="window": o=np.where(edge,"inlet",o)
        return np.where(below,"window",o)
    X=X/1000; X=X[::-1]; M2=M[::-1]; pp=lambda ax,sd,i,j,k:pt(ax,(1-sd) if ax==0 else sd,I-1-i,j,k); m=poly(X,M2,pp); save(d,m,dict(inlet="patch",outlet="patch")); Bn=[b[0] for b in m[4]]
    q=lps/2e3; hot=[b for b in("frame","window","post") if b in Bn]; cold=[b for b in("guard","lip","pane") if b in Bn]; Um=q/(np.interp(350,*WID.T)*G/1e3); end=end or max(.25,5*(z1-z0)/1e3/Um)
    fields(d,Tw,Ta,f"type flowRateInletVelocity; volumetricFlowRate constant {q}; extrapolateProfile no; value uniform (0 0 0);",n,end,co,hot,cold,U0=f"(0 0 {Um/4})"); nu=float(air.mu(Ta)/air.rho(Ta)); json.dump(dict(duct=1,cells=K,lps_both=lps,entry=entry,lever=lever,Tw_C=Tw-273.15,Ta_C=Ta-273.15,U_mean=Um,Re=Um*2*G/nu,length_mm=z1-(291 if entry=="window" else z0),patches=Bn,cells_total=int(M.sum()),end=end),open(d+"/case.json","w"))
def fins(d,cells=6,pitch=4.,thick=1.,rib=6.,lps=1.5,long=107.,wide=80.4,n=1,Tw=60.,Ta=30.,end=None,co=2.,up=8.,down=25.,both=0):
    """the plate that carries both drive stages, its fins in the blown air, a lid on the fin tips: half a passage and half a fin, mirrored. cells: over half a passage. All the air goes between the fins. both=1: plates on both ends of the ribs, both warm (two stages back to back). Metal at one temperature (aluminium, fin efficiency above 0.98)"""
    Tw+=273.15;Ta+=273.15; s=pitch-thick; q=lps/1e3/(wide/pitch)/2; K=max(6,round(cells*rib/s*1.4/2)*2); a=np.linspace(0,1,int(cells)+1); xf=s/2*np.tanh(.9*a)/tanh(.9); hx=xf[-1]-xf[-2]; m=max(2,round(thick/2/hx/1.5)); x=np.r_[xf,s/2+np.linspace(0,thick/2,m+1)[1:]]; y=rows(K,2.)*rib/(G*1e3)*1e3; hz=max(hx*2.5,.25)
    def seg(L,h0,g=1.12,top=2.5): 
        o=[0.]; h=h0
        while o[-1]<L: o.append(o[-1]+h); h=min(h*g,top*4*h0)
        return np.array(o)*L/o[-1]
    hf=.6*hx; A=seg(long/2,hf); z=np.r_[-seg(up,hf)[::-1],A[1:],(long-A[::-1])[1:],long+seg(down,hf)[1:]]; I,J=len(x)-1,len(z)-1; X=np.stack(np.meshgrid(-x,z,y,indexing="ij"),-1)[...,[0,2,1]]/1e3; xc=(x[1:]+x[:-1])/2; zc=(z[1:]+z[:-1])/2; M=np.ones((I,J,K),bool); M[np.ix_(xc>s/2,(zc>0)&(zc<long))]=False
    def pt(ax,sd,i,j,k):
        j=np.clip(j,0,J-1); on=(zc[j]>0)&(zc[j]<long)
        if ax==2: return np.where(((sd==0)|bool(both))&on,"base","lid")
        if ax==1: return np.where((j==0)&(sd==0),"inlet",np.where((j==J-1)&(sd==1),"outlet","fin"))
        return np.where((sd==1)&on,"fin","mirror1" if sd==1 else "mirror0")
    save(d,poly(X,M,pt),dict(inlet="patch",outlet="patch",mirror0="symmetryPlane",mirror1="symmetryPlane")); Um=q/(s/2*rib*1e-6); end=end or 4*(long+up+down)/1e3/Um; Dh=2*s*rib/(s+rib); nu=float(air.mu(Ta)/air.rho(Ta))
    fields(d,Tw,Ta,f"type fixedValue; value uniform (0 0 {q/(pitch/2*rib*1e-6)});",n,end,co,["base","fin"],["lid"],dict(mirror0="type symmetryPlane;",mirror1="type symmetryPlane;"),f"(0 0 {Um})"); json.dump(dict(fins=1,both=both,cells=int(cells),cells_total=int(M.sum()),pitch=pitch,thick=thick,rib=rib,lps=lps,halves=2*wide/pitch,q=q,Tw_C=Tw-273.15,Ta_C=Ta-273.15,U=Um,Re=Um*Dh/1e3/nu,end=end),open(d+"/case.json","w"))
def cloth(d,cells=6,gap=15.,lps=1.5,mm_s=100.,zin=60.,zout=490.,dT=20.,Ta=30.,hem=50.,top=900.,n=1,end=60.,co=2.,slit=2.2,skin=0,half=0,wide=50.,high=12.,fine=2.,frames=0.,front=0,down=0.,far=1500.):
    """the leg as a plain round body of 88 mm inside a trouser leg, a slice of the round. Air is drawn in at height zin (mm over the ground) and let out at zout, hem open at height hem. mm_s: the cloth's air permeability, mm/s at 100 Pa, taken proportional to pressure. zin below hem: inlet outside the trouser. Boot and leg one body, no wind, nobody walks, ground closed, trouser shut at the top. The air leaves dT warmer than it was drawn in (20 K: 34 W at 1.5 l/s). An outlet below the hem is a slit of 2.2 mm all round, 6 cm2, 2.5 m/s: a real one is a single jet to the rear and reaches further.
    half=1: half the leg in three dimensions, mirrored at its middle plane; the opening near the floor is then one mouth over the heel, wide x high mm, and blows straight to the rear. front=1: the inlet is one mouth in FRONT, wide x 12 mm, at zin, not a ring. far: from the cloth to the open border of the room, mm; side and ceiling let room air in at Ta. down: degrees the jet points below level. fine: degrees a cell behind the heel. frames: seconds of which 60 pictures a second are kept, on the middle plane. skin: temperature of the leg below z 500, 0: gives no heat"""
    Ta+=273.15; R=44.; tc=1.; cw=gap/int(cells); hb=(high/2 if half else slit/2) if zout<100 else 15.; hi=6. if front else high/2 if half and zin<100 else 10.
    r=[R]+list(R+gap*np.linspace(0,1,int(cells)*2+1)[1:])+[R+gap+tc/2,R+gap+tc]; h=cw/2
    while r[-1]<R+far: h=min(h*1.15,max(20.,far/30)); r.append(r[-1]+h)
    r=np.array(r); hz=cw; brk=sorted({0.,hem,max(0.,zin-hi),zin+hi,zout-hb,zout+hb,top,top+250.}|({500.} if max(zin,zout)<500 else set())|({120.,470.} if half else set())); z=[0.]
    for a,b in zip(brk[:-1],brk[1:]): m=max(1,round((b-a)/(hz if b<=530 and not(half and a>=120 and b<=470) else 2*hz if b<=530 else 3*hz))); z+=list(np.linspace(a,b,m+1)[1:])
    z=np.array(z); I,J=len(r)-1,len(z)-1; w=0. if half else radians(2.5); an=np.array([-w,w]); hw=wide/2/R; low=min(zin,zout)
    if half:
        nf=max(3,round(degrees(hw)/fine)); b=list(pi-hw*np.linspace(0,1,nf+1)); e=hw/nf
        while b[-1]>0: b.append(b[-1]-e); e=min(e*1.12,radians(12)); b[-1]=0. if b[-1]<e/2 else b[-1]
        an=np.array(b[::-1])
        if front: k=an[an>pi/2+.02]; an=np.r_[pi-k[::-1],k]      # as fine in front of the inlet as behind the heel
    X=np.zeros((I+1,len(an),J+1,3))
    for k,q in enumerate(an): X[:,k,:,0]=(r*cos(q))[:,None]/1e3; X[:,k,:,1]=(r*sin(q))[:,None]/1e3 if 0<q<pi or not half else 0.; X[:,k,:,2]=z[None]/1e3
    ac=(an[1:]+an[:-1])/2; NA=len(ac)
    rc=(r[1:]+r[:-1])/2; zc=(z[1:]+z[:-1])/2; M=np.ones((I,NA,J),bool); it=(rc<R+gap)[:,None]&(zc>top)[None]; M&=~it[:,None,:]
    def pt(ax,sd,i,j,k):
        k=np.clip(k,0,J-1); i=np.clip(i,0,I-1)
        if ax==1: return np.full(len(i),"back" if sd==0 else "front")
        at=ac[np.clip(j,0,NA-1)]>pi-hw-1e-9
        if ax==0: return np.where((sd==1)&(i==I-1),"room",np.where((np.abs(zc[k]-zin)<hi)&((ac[np.clip(j,0,NA-1)]<hw) if front else (at|(not half)|(zin>100))),"draw",np.where((np.abs(zc[k]-zout)<hb)&(at|(not half)|(zout>100)),"blow",np.where(zc[k]<500,"skin","leg")))) if sd==0 or True else None
        return np.where((sd==0)&(k==0),"ground",np.where((sd==1)&(k==J-1),"room","leg"))
    def pq(ax,sd,i,j,k):
        o=pt(ax,sd,i,j,k)
        if ax==0 and sd==0: o=np.where(np.clip(i,0,I-1)>0,"leg",o)
        if ax==2 and sd==0: o=np.where(k==0,"ground","leg")
        return o
    save(d,poly(X,M,pq),dict(draw="patch",blow="patch",room="patch",back="symmetryPlane" if half else "wedge",front="symmetryPlane" if half else "wedge")); q=lps/1e3*(.5 if half else 5/360); side={k:"type symmetryPlane;" if half else "type wedge;" for k in("back","front")}; D=100/(1.87e-5*mm_s/1e3*tc/1e3)
    case.dec(d,n); case.common(d,"laminar",end=end,dt=1e-4,co=co,avg=end*.5,maxdt=.03,write=end/4,nno=0); wl="~(leg|skin|ground)"
    case.field(d,"U",case.DU,"(0 0 0)",{**side,wl:"type noSlip;","draw":f"type flowRateInletVelocity; massFlowRate constant {-q*float(air.rho(Ta)):.8g}; rho rho; rhoInlet {float(air.rho(Ta)):.5g}; value uniform (0 0 0);","blow":f"type fixedValue; value uniform ({-q*(Ta+dT)/Ta/(R*sin(hw)*high*1e-6):.6g} 0 {-q*(Ta+dT)/Ta/(R*sin(hw)*high*1e-6)*tan(radians(down)):.6g});" if half and down else f"type flowRateInletVelocity; massFlowRate constant {q*float(air.rho(Ta)):.8g}; rho rho; rhoInlet {float(air.rho(Ta+dT)):.5g}; value uniform (0 0 0);","room":"type pressureInletOutletVelocity; value uniform (0 0 0);"})
    case.field(d,"T",case.DT,Ta,{**side,"~(leg|ground)":"type zeroGradient;","skin":f"type fixedValue; value uniform {skin+273.15};" if skin else "type zeroGradient;","draw":"type zeroGradient;","blow":f"type outletMappedUniformInlet; outlets {{ draw {{ fraction 1; offset {dT}; }} }} value uniform {Ta+dT};","room":f"type inletOutlet; inletValue uniform {Ta}; value uniform {Ta};"}); case.field(d,"p_rgh",case.DP,1e5,{**side,"~(leg|skin|ground|draw|blow)":"type fixedFluxPressure; value uniform 1e5;","room":"type totalPressure; rho rho; psi none; gamma 1; p0 uniform 1e5; value uniform 1e5;"}); case.field(d,"p",case.DP,1e5,{**side,"~(leg|skin|ground|draw|blow|room)":"type calculated; value uniform 1e5;"})
    case.field(d,"used","[0 0 0 0 0 0 0]",0,{**side,wl:"type zeroGradient;","draw":"type zeroGradient;","blow":"type fixedValue; value uniform 1;","room":"type inletOutlet; inletValue uniform 0; value uniform 0;"})
    for f,a,b in(("fvSchemes","divSchemes {","divSchemes { div(phi,used) Gauss limitedLinear 1;"),("fvSolution","solvers {","solvers { used { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0; }")):
        t=open(f"{d}/system/{f}").read(); k=a.split()[0]; i=t.index("{",t.index(k)); t2=t[:i+1]+b.split("{",1)[1]+t[i+1:]; assert t2!=t,f; open(f"{d}/system/{f}","w").write(t2)
    a,b=(R+gap)/1e3,(R+gap+tc)/1e3; case.w(d,"system/topoSetDict","dictionary",f"actions ( {{ name cloth; type cellZoneSet; action new; source cylinderAnnulusToCell; p1 (0 0 {hem/1e3}); p2 (0 0 {top/1e3}); outerRadius {b*cos(w)+2e-5}; innerRadius {a*cos(w)-2e-5}; }} );\n"); case.w(d,"constant/fvOptions","dictionary",f"cloth {{ type explicitPorositySource; active yes; explicitPorositySourceCoeffs {{ selectionMode cellZone; cellZone cloth; type DarcyForchheimer; d ({D:.4g} {D:.4g} {D:.4g}); f (0 0 0); coordinateSystem {{ origin (0 0 0); e1 (1 0 0); e2 (0 1 0); }} }} }}\n")
    s=open(d+"/system/controlDict").read().rstrip()[:-1]+' draw { type surfaceFieldValue; libs (fieldFunctionObjects); fields (T used p_rgh); operation weightedAverage; weightField phi; regionType patch; name draw; writeFields no; writeControl timeStep; writeInterval 20; log no; } blow { $draw; operation areaAverage; name blow; } used { type scalarTransport; libs (solverFunctionObjects); field used; phi phi; rho rho; D 2.6e-5; resetOnStartUp false; writeControl none; log no; } under { type probes; libs (sampling); fields (p_rgh T); writeControl timeStep; writeInterval 20; probeLocations ('+" ".join(f"({(R+gap*.5)/1e3:.5f} 0 {h/1e3})" for h in(hem+10,270,440,540,850))+'); } border { type surfaceFieldValue; libs (fieldFunctionObjects); fields (T); operation weightedSum; weightField phi; regionType patch; name room; writeFields no; writeControl timeStep; writeInterval 20; log no; } net { $border; fields (phi); operation sum; weightField none; } drawn { $border; name draw; } blown { $border; name blow; } inside { type volFieldValue; libs (fieldFunctionObjects); fields (T used); operation weightedVolAverage; weightField rho; regionType all; writeFields no; writeControl timeStep; writeInterval 20; log no; } '+(f'pic {{ type surfaces; libs (sampling); surfaceFormat vtk; formatOptions {{ vtk {{ format binary; }} }} fields (T U used); interpolationScheme cell; writeControl adjustableRunTime; writeInterval {1/60:.8f}; timeEnd {frames}; surfaces {{ mid {{ type patch; patches (back front); interpolate false; triangulate false; }} }} }} ' if frames else '')+'}\n'; open(d+"/system/controlDict","w").write(s)
    json.dump(dict(cloth=1,cells=int(cells),cells_total=int(M.sum()),gap=gap,lps=lps,mm_s=mm_s,zin=zin,zout=zout,hem=hem,dT=dT,skin=skin,half=half,mouth=[wide,high] if half else None,frames=frames,far=far,front=front,down=down,Ta_C=Ta-273.15,end=end),open(d+"/case.json","w"))
if __name__=="__main__": {"flat":flat,"duct":duct,"fins":fins,"cloth":cloth}[sys.argv[1]](sys.argv[2],**{k:case.num(v) for k,v in(a.split("=",1) for a in sys.argv[3:])})
