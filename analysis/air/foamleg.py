"""The whole air of the leg in OpenFOAM, beside the card: suction side, both fans, chimneys, guards, ankle hollow, out to the room. Same cells, same walls (also where a triangle passes between two cells) as duct.py hands to the card.
   python foamleg.py make <case folder> <grids> <W0|W0S|...> h=0.7 dp_left=150 dp_right=150 n=32 end=240      needs way_<h>, rooms, skin, duct_wall.npz; no package but numpy, scipy, numba
   The flow is solved first (it stands after some 80 to 100 rounds from rest, 24 December), its mean is taken over the second half of the rounds, and each heat is then solved once, tightly, on that mean flow.
   python foamleg.py seed <case folder> <field.npz of a coarser mesh>
   python foamleg.py read <case folder>      after reconstructPar: heat of every wall, and field.npz in the card's own form, so that duct.py close, guards, regions read it
Settled laminar flow. Fan: an even push over its disc. Heat: one carried share per wall (1 on that wall, 0 in the room, no flow of heat through other walls), conductivity and density those of the card.
   python foamleg.py test       the cutting of the walls on a ball against the exact answer"""
import sys,os,json,re,types,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.dont_write_bytecode=True
RHO,NU,CP=1.13,1.7e-5,1007.; AL=NU/.71; HOT={4:"plate",6:"ankle",7:"knee",16:"frame_l",17:"frame_r"}; HEAT=dict(plate=["plate"],ankle=["ankle"],knee=["knee"],frame=["frame_l","frame_r"])
def links(v,f,kd,lo,h,sh):
    """for each axis and each cell: which kind of surface stands between its middle and the next middle along +axis, seen from below and from above (0: none)"""
    from numba import njit
    @njit(cache=False)
    def go(v,f,kd,lo,h,sh,d,a,b,near,far,A,B):
        for t in range(len(f)):
            p,q,r=v[f[t,0]],v[f[t,1]],v[f[t,2]]
            a0=max(0,int(np.ceil((min(p[a],q[a],r[a])-lo[a])/h-.5-1e-9))); a1=min(sh[a]-1,int(np.floor((max(p[a],q[a],r[a])-lo[a])/h-.5+1e-9))); b0=max(0,int(np.ceil((min(p[b],q[b],r[b])-lo[b])/h-.5-1e-9))); b1=min(sh[b]-1,int(np.floor((max(p[b],q[b],r[b])-lo[b])/h-.5+1e-9)))
            D=(q[a]-p[a])*(r[b]-p[b])-(q[b]-p[b])*(r[a]-p[a])
            if abs(D)<1e-14: continue
            for i in range(a0,a1+1):
                for j in range(b0,b1+1):
                    x=lo[a]+(i+.5)*h-p[a]; y=lo[b]+(j+.5)*h-p[b]; m=(x*(r[b]-p[b])-y*(r[a]-p[a]))/D; n=((q[a]-p[a])*y-(q[b]-p[b])*x)/D
                    if m<-1e-7 or n<-1e-7 or m+n>1+1e-7: continue
                    s=(p[d]+m*(q[d]-p[d])+n*(r[d]-p[d])-lo[d])/h-.5; k=int(np.floor(s))
                    if k<0 or k>=sh[d]-1: continue
                    e=s-k; c=(k,i,j) if d==0 else ((i,k,j) if d==1 else (i,j,k))
                    if e<near[c]: near[c]=e; A[c]=kd[t]
                    if e>=far[c]: far[c]=e; B[c]=kd[t]
    R=[]; v=np.asarray(v,float); lo=np.asarray(lo,float); s3=np.array(sh,np.int64)
    for d,(a,b) in enumerate(((1,2),(0,2),(0,1))): n_,f_=np.full(sh,2.,np.float32),np.full(sh,-1.,np.float32); A,B=np.zeros(sh,np.uint8),np.zeros(sh,np.uint8); go(v,np.asarray(f,np.int64),kd,lo,h,s3,d,a,b,n_,f_,A,B); R.append((A,B)); del n_,f_
    return R
def world(W,case,h):
    """cells and walls exactly as duct.run hands them to the card, stopped just before the solver"""
    class Stop(Exception): pass
    got={}
    def Net(kind,*a,**k): got.update(kind=kind.copy(),zone=k["zone"].copy()); raise Stop
    sys.modules["net"]=types.SimpleNamespace(Net=Net); os.environ["CLOSED"]="1"; import duct; duct.cutter=lambda *a:None
    try: duct.run(W,case,h,1.,0.,6.,max(.05*h/.7,.05))
    except Stop: pass
    s=np.load(f"{W}/skin.npz"); lo=np.load(f"{W}/way_{h:g}.npz")["lo"].astype(float); pad=max(0,int(np.ceil((duct.FREE-15)/h))) if duct.FREE else 0; lo=lo-np.array([pad*h,pad*h,0.]); return got["kind"],got["zone"],lo,links(s["v"],s["f"],duct.sides(s),lo,h,got["kind"].shape),duct
def b_write(p,cls,obj,loc,body): open(p,"wb").write((f'FoamFile {{ version 2.0; format binary; arch "LSB;label=32;scalar=64"; class {cls}; location "{loc}"; object {obj}; }}\n').encode()+body)
def blist(a): return str(len(a)).encode()+b"\n("+np.ascontiguousarray(a).tobytes()+b")\n"
def mesh(d,X,Q,O,N,B,zones):
    p=d+"/constant/polyMesh/"; os.makedirs(p,exist_ok=True); L="constant/polyMesh"; i4=lambda a:np.asarray(a,"<i4"); b_write(p+"points","vectorField","points",L,blist(np.asarray(X,"<f8"))); b_write(p+"faces","faceCompactList","faces",L,blist(i4(np.arange(len(Q)+1)*4))+blist(i4(Q).ravel())); b_write(p+"owner","labelList","owner",L,blist(i4(O))); b_write(p+"neighbour","labelList","neighbour",L,blist(i4(N)))
    open(p+"boundary","w").write("FoamFile { version 2.0; format ascii; class polyBoundaryMesh; object boundary; }\n"+f"{len(B)}\n(\n"+"".join(f"{b} {{ type {'patch' if b=='room' else 'wall'}; nFaces {n}; startFace {s}; }}\n" for b,n,s in B)+")\n")
    open(p+"cellZones","w").write("FoamFile { version 2.0; format ascii; class regIOobject; object cellZones; }\n"+f"{len(zones)}\n(\n"+"".join(f"{n} {{ type cellZone; cellLabels List<label> {len(c)}\n(\n"+"\n".join(map(str,c))+"\n); }\n" for n,c in zones.items())+")\n")
def joined(k,R):
    """the one large body of air that reaches the room past every wall. Pockets have no pressure level; loose cells at the room's border have no flow and an empty heat equation (both stopped the solver)"""
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    A=k==0; I=np.full(k.shape,-1,np.int32); n=int(A.sum()); I[A]=np.arange(n); P,Q=[],[]; seed=np.zeros(n,bool)
    for a in range(3):
        lo_,hi_=[slice(None)]*3,[slice(None)]*3; lo_[a],hi_[a]=slice(0,-1),slice(1,None); lo_,hi_=tuple(lo_),tuple(hi_); p,q=I[lo_],I[hi_]; free=R[a][0][lo_]==0; e=(p>=0)&(q>=0)&free; P.append(p[e]); Q.append(q[e]); seed[p[(p>=0)&(k[hi_]==255)&free]]=1; seed[q[(q>=0)&(k[lo_]==255)&free]]=1
    P,Q=np.concatenate(P),np.concatenate(Q); _,c=connected_components(coo_matrix((np.ones(len(P),np.int8),(P,Q)),(n,n)),directed=False); M=np.zeros(k.shape,bool); big=np.bincount(c).argmax(); assert seed[c==big].any(); M[A]=c==big; return M
def inner(j):
    """the fan's layers but the two outermost on each side: there the push begins and ends within one cell, and the velocity kept in the cells' middles (not the flow through their faces) stands metres a second off"""
    return (j>=j.min()+2)&(j<=j.max()-2)
def seed(d,f):
    """velocity and pressure of a coarser mesh, nearest cell, as the first guess of this case; no result depends on it once the rounds have settled"""
    o=np.load(f); z=np.load(d+"/cells.npz"); g=np.full(int(np.prod(o["shape"])),-1,np.int64); g[o["idx"]]=np.arange(len(o["idx"])); g=g.reshape(tuple(o["shape"])); h=float(z["h"]); ix=np.stack(np.unravel_index(z["idx"],tuple(z["shape"])),1); p=np.floor((z["lo"]+(ix+.5)*h-o["lo"])/float(o["h"])).astype(int); p=np.clip(p,0,np.array(g.shape)-1); j=g[tuple(p.T)]; u=np.where(j[:,None]>=0,o["u"][j],0.).astype(float); u[:,3]/=RHO
    for q,c,w in(("U","vector",u[:,:3]),("p","scalar",u[:,3])):
        t=open(f"{d}/0/{q}").read(); i=t.index("internalField"); e=t.index(";",i); open(f"{d}/0/{q}","w").write(t[:i]+f"internalField nonuniform List<{c}> {len(w)}\n(\n"+"\n".join(("(%.5g %.5g %.5g)"%tuple(v) for v in w) if c=="vector" else ("%.5g"%v for v in w))+"\n)"+t[e:])
    print("seeded from",f,"cells with no neighbour there",int((j<0).sum()))
def make(d,W,case,h=.7,dp_left=150.,dp_right=150.,n=32,end=240):
    import gap as g; k,zone,lo,R,duct=world(W,case,h); M=joined(k,R); print("cells",int(M.sum()),"left out, cut off from the room by walls:",int((k==0).sum()-M.sum()),flush=True); k=np.where((k==0)&~M,1,k).astype(np.uint8); idx=np.argwhere(M); a0=idx.min(0); b0=idx.max(0)+1; sl=tuple(slice(p,q) for p,q in zip(a0,b0)); m=M[sl]; K=np.pad(k,1,constant_values=255); name=np.array(["wall"]*256,object); name[255]="room"
    for q,t in HOT.items(): name[q]=t
    def pt(ax,side,i,j,kk):
        c=[np.asarray(t)+a for t,a in zip((i,j,kk),a0)]; o=[t+1 for t in c]; o[ax]=o[ax]+(1 if side else -1); q=K[tuple(o)]; l=list(c); l[ax]=l[ax]-(0 if side else 1); ok=l[ax]>=0; l[ax]=np.maximum(l[ax],0); t=R[ax][0 if side else 1][tuple(l)]; return name[np.where((t>0)&ok&(q!=255),t,q)]
    X=np.stack(np.meshgrid(*[(lo[a]+np.arange(a0[a],b0[a]+1)*h)*1e-3 for a in range(3)],indexing="ij"),-1); Xp,Qf,O,Ne,B=g.poly(X,m,pt); del X
    ci=np.argwhere(m); ni=len(Ne); A=ci[O[:ni]]+a0; ax=(ci[Ne]+a0-A).argmax(1); lk=np.zeros((ni,2),np.uint8)
    for a in range(3): q=ax==a; c=tuple(A[q].T); lk[q,0]=R[a][0][c]; lk[q,1]=R[a][1][c]
    w=lk[:,0]>0; print("inner faces made walls by triangles",int(w.sum()),flush=True); P={b:[[O[s:s+c]],[Qf[s:s+c]]] for b,c,s in B}
    for own,qf,kd in((O[:ni][w],Qf[:ni][w],lk[w,0]),(Ne[w],Qf[:ni][w][:,::-1],lk[w,1])):
        nm=name[kd]
        for b in np.unique(nm.astype(str)): e=nm==b; P.setdefault(b,[[],[]]); P[b][0].append(own[e]); P[b][1].append(qf[e])
    O2,Q2,B2=[O[:ni][~w]],[Qf[:ni][~w]],[]; at=int((~w).sum())
    for b in sorted(P): o=np.concatenate(P[b][0]); q=np.concatenate(P[b][1]); s=np.argsort(o,kind="stable"); O2.append(o[s]); Q2.append(q[s]); B2.append((b,len(o),at)); at+=len(o)
    z=zone[sl][m]; Z={"fanl":np.flatnonzero(z==1),"fanr":np.flatnonzero(z==2),"foam":np.flatnonzero(z==200)}; Z.update({q+"m":Z[q][inner(ci[Z[q]][:,1])] for q in("fanl","fanr")}); mesh(d,Xp,np.concatenate(Q2),np.concatenate(O2),Ne[~w],B2,Z); area={b:round(c*h*h/100,1) for b,c,_ in B2}; print("patches cm2",area,flush=True)
    ny=[len(np.unique(ci[Z[q]][:,1])) for q in("fanl","fanr")]; F=[t/(RHO*c*h*1e-3) for t,c in zip((dp_left,dp_right),ny)]; hd=lambda c,o:f"FoamFile {{ version 2.0; format ascii; class {c}; object {o}; }}\n"
    for q in("0","system"): os.makedirs(f"{d}/{q}",exist_ok=True)
    wr=lambda p,s:open(f"{d}/{p}","w").write(s); wl='"(wall|plate|ankle|knee|frame_l|frame_r)"'
    wr("0/U",hd("volVectorField","U")+f"dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {{ room {{ type pressureInletOutletVelocity; value uniform (0 0 0); }} {wl} {{ type noSlip; }} }}\n"); wr("0/p",hd("volScalarField","p")+f"dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; boundaryField {{ room {{ type totalPressure; p0 uniform 0; value uniform 0; }} {wl} {{ type zeroGradient; }} }}\n")
    for t,ws in HEAT.items(): wr("0/T"+t,hd("volScalarField","T"+t)+"dimensions [0 0 0 0 0 0 0]; internalField uniform 0; boundaryField { room { type inletOutlet; inletValue uniform 0; value uniform 0; } "+" ".join(f"{b} {{ type {'fixedValue; value uniform 1' if b in ws else 'zeroGradient'}; }}" for b in area if b!="room")+" }\n")
    wr("constant/transportProperties",hd("dictionary","transportProperties")+f"transportModel Newtonian; nu [0 2 -1 0 0 0 0] {NU};\n"); wr("constant/turbulenceProperties",hd("dictionary","turbulenceProperties")+"simulationType laminar;\n"); D=8.33/(2.6*.0098)/(RHO*NU)
    wr("constant/fvOptions",hd("dictionary","fvOptions")+"".join(f"{q} {{ type vectorSemiImplicitSource; active yes; selectionMode cellZone; cellZone {q}; volumeMode specific; sources {{ U ((0 {s*a:.6g} 0) 0); }} }}\n" for q,s,a in(("fanl",1,F[0]),("fanr",-1,F[1])))+(f"foam {{ type explicitPorositySource; active yes; explicitPorositySourceCoeffs {{ selectionMode cellZone; cellZone foam; type DarcyForchheimer; d ({D:.5g} {D:.5g} {D:.5g}); f (0 0 0); coordinateSystem {{ origin (0 0 0); e1 (1 0 0); e2 (0 1 0); }} }} }}\n" if len(Z["foam"]) else ""))
    st=lambda t:f"T{t} {{ type scalarTransport; libs (solverFunctionObjects); field T{t}; phi phiMean; D {AL:.6g}; nCorr 20; tolerance 1e-6; resetOnStartUp false; timeStart {int(end)-3.5}; writeControl writeTime; log yes; }}"; av=lambda q:f"{q} {{ type volFieldValue; libs (fieldFunctionObjects); fields (U); operation volAverage; regionType cellZone; name {q}m; writeFields false; writeControl timeStep; writeInterval 5; log no; }}"
    wr("system/controlDict",hd("dictionary","controlDict")+f"application simpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime {int(end)}; deltaT 1; writeControl timeStep; writeInterval {int(end)}; purgeWrite 1; writeFormat binary; writePrecision 8; runTimeModifiable false;\nfunctions {{ stop {{ type abort; libs (utilityFunctionObjects); file \"<case>/stop\"; action noWriteNow; }} mean {{ type fieldAverage; libs (fieldFunctionObjects); timeStart {int(end*.5)}; writeControl writeTime; fields ( "+" ".join(f"{q} {{ mean on; prime2Mean off; base iteration; }}" for q in("U","p","phi"))+" ); } "+" ".join([av("fanl"),av("fanr")]+[st(t) for t in HEAT])+f" room {{ type surfaceFieldValue; libs (fieldFunctionObjects); fields (phi); operation sumMag; regionType patch; name room; writeFields false; writeControl timeStep; writeInterval 5; log no; }} out {{ type surfaceFieldValue; libs (fieldFunctionObjects); fields ("+" ".join("T"+t for t in HEAT)+f"); operation weightedSum; weightField phiMean; regionType patch; name room; writeFields false; timeStart {int(end)-3.5}; writeControl timeStep; writeInterval 1; log no; }} }}\n")          # out: the heat that leaves with the air into the room after each of the last four rounds
    wr("system/fvSchemes",hd("dictionary","fvSchemes")+"ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; "+" ".join(f"div(phi,T{t}) bounded Gauss limitedLinear 1;" for t in HEAT)+" } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n")
    wr("system/fvSolution",hd("dictionary","fvSolution")+'solvers { p { solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.05; nCellsInCoarsestLevel 1000; } U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.05; } "T.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-9; relTol 0.001; maxIter 2000; } } SIMPLE { consistent yes; nNonOrthogonalCorrectors 0; } relaxationFactors { equations { U 0.8; "T.*" 1; } fields { p 0.9; } }\n'); wr("system/decomposeParDict",hd("dictionary","decomposeParDict")+f"numberOfSubdomains {int(n)}; method scotch;\n")
    np.savez(d+"/cells.npz",idx=np.flatnonzero(M).astype(np.int32),shape=np.array(k.shape),lo=lo,h=h,zone=zone[M],faces=np.array([[s,c] for _,c,s in B2]),names=np.array([b for b,_,_ in B2]),owner=np.concatenate(O2)[B2[0][2]:].astype(np.int32),thick=np.array(ny)); json.dump(dict(case=case,h=h,cells=int(M.sum()),area_cm2=area,dp=[dp_left,dp_right],end=int(end)),open(d+"/case.json","w"))
def field(p,w):
    b=open(p,"rb").read(); i=b.index(b"internalField"); e=b.index(b"\n",i); j=b.index(b"(",e if b"List" in b[i:e+1] else i); n=int(re.search(rb"(\d+)\s*$",b[i:j]).group(1)); return np.frombuffer(b[j+1:j+1+8*w*n],"<f8").reshape((n,w) if w>1 else n)
def read(d):
    z=np.load(d+"/cells.npz"); c=json.load(open(d+"/case.json")); t=max((q for q in os.listdir(d) if re.fullmatch(r"[1-9]\d*",q)),key=int); g=lambda q,w=1:field(f"{d}/{t}/{q}Mean" if os.path.exists(f"{d}/{t}/{q}Mean") else f"{d}/{t}/{q}",w); U=g("U",3); p=g("p")*RHO; T=np.array([g("T"+q) for q in HEAT]); h=float(z["h"]); n0=z["faces"][0,0]; out={}
    for q,(n,ws) in enumerate(HEAT.items()):
        for b in ws:
            if b in list(z["names"]): s,m=z["faces"][list(z["names"]).index(b)]; o=z["owner"][s-n0:s-n0+m]; out[b]=round(float(RHO*CP*AL*((1-T[q][o])/(h*.5e-3)).sum()*(h*1e-3)**2),4)
    Q=[]
    ij=np.unravel_index(z["idx"],tuple(z["shape"]))[1]
    for i,s in((1,1),(2,-1)): m=np.flatnonzero(z["zone"]==i); m=m[inner(ij[m])]; Q.append(round(float(s*U[m,1].sum()*(h*1e-3)**2/len(np.unique(ij[m]))*1e3),4))
    S={}
    for q in("fanl","fanr"):
        v=np.array([float(l.replace("(","").replace(")","").split()[2]) for f in sorted(os.listdir(f"{d}/postProcessing/{q}"),key=float) for l in open(f"{d}/postProcessing/{q}/{f}/volFieldValue.dat") if l[0]!="#"]); S[q]=dict(swing_percent=round(float(100*v[-20:].std()/abs(v[-20:].mean())),2),last_quarter_against_the_one_before=round(float(100*(v[-(len(v)//4):].mean()/v[-(len(v)//2):-(len(v)//4)].mean()-1)),2))
    P=f"{d}/postProcessing/out"; E=[[float(x) for x in l.split()[1:]] for f in sorted(os.listdir(P),key=float) for l in open(f"{P}/{f}/surfaceFieldValue.dat") if l[0]!="#"]; W={n:round(sum(v for b,v in out.items() if b in ws),4) for n,ws in HEAT.items()}; K={n:dict(walls_give_W_K=W[n],air_carries_out_W_K=round(RHO*CP*E[-1][q],4),off_percent=round(100*(RHO*CP*E[-1][q]/W[n]-1),2) if W[n] else None,change_in_the_last_round_percent=round(100*(E[-1][q]/E[-2][q]-1),2) if len(E)>1 and E[-2][q] else None) for q,n in enumerate(HEAT)}
    print(json.dumps(dict(case=c["case"],h=h,cells=c["cells"],steps=int(t),dp_Pa=c["dp"],l_s=dict(left=Q[0],right=Q[1],sum=round(sum(Q),4)),settled=S,cells_out_of_range_percent=round(float(100*((T.sum(0)>1.03)|(T.min(0)<-.03)).mean()),3),heat_W_K=out,heat_closes=K)),flush=True)
    np.savez(d+"/field.npz",idx=z["idx"],shape=z["shape"],lo=z["lo"],h=h,C=1e6,thick=z["thick"],u=np.c_[U,p].astype(np.float32),T=T.astype(np.float32),zone=z["zone"],series=np.zeros((1,8)))
def test():
    import math; n,mm=60,90; th=np.linspace(0,math.pi,n+1); ph=np.linspace(0,2*math.pi,mm,endpoint=False); v=np.array([[10*math.sin(a)*math.cos(b),10*math.sin(a)*math.sin(b),10*math.cos(a)] for a in th for b in ph]); f=[]
    for i in range(n):
        for j in range(mm): a,b,c,e=i*mm+j,i*mm+(j+1)%mm,(i+1)*mm+j,(i+1)*mm+(j+1)%mm; f+=[[a,c,b],[b,c,e]]
    h=.7; lo=np.array([-12.03,-12.01,-12.07]); sh=(35,35,35); R=links(v,np.array(f),np.full(len(f),4,np.uint8),lo,h,sh); X=np.stack(np.meshgrid(*[lo[a]+(np.arange(35)+.5)*h for a in range(3)],indexing="ij"),-1); I=(X**2).sum(-1)<10**2; bad=0; tot=0
    for a in range(3): q=(I!=np.roll(I,-1,a))&(np.abs((X**2).sum(-1)**.5-10)>.03)&(np.abs((np.roll(X,-1,a)**2).sum(-1)**.5-10)>.03); s=[slice(None)]*3; s[a]=slice(0,-1); bad+=int((q[tuple(s)]&(R[a][0][tuple(s)]==0)).sum()); tot+=int(q[tuple(s)].sum())
    print("ball of facets, at most 0.02 inside the round one: links with both ends more than 0.03 off the surface that cross it",tot,"missed",bad); return bad==0
if __name__=="__main__":
    a=sys.argv
    if a[1]=="make": make(a[2],a[3],a[4],**{k:float(v) for k,v in(t.split("=") for t in a[5:])})
    elif a[1]=="read": read(a[2])
    elif a[1]=="seed": seed(a[2],a[3])
    elif a[1]=="test": sys.exit(0 if test() else 1)
