"""The suction side of the duct in OpenFOAM: the second code beside the card. Same cells, same walls (a wall also where a triangle cuts between two cells), same flow through each fan, settled laminar flow.
   python foamduct.py make <case> <folder of the grids> W0 h=0.7 left=.5 right=.5 z0=174      writes the mesh and the case
   python foamduct.py card <npz of the card's run>      the card's total pressure between the same two sections
   python foamduct.py read <case>
From z0, just above the foam, to the front plane of each fan. The pressure at z0 is 0; what is told is the total pressure lost from there to the fans. Leaks to the room are walls here: this compares two codes, it does not rate the leg. Nothing here has been built."""
import sys,os,json,types,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); RHO,NU=1.13,1.7e-5
def kinds(W,case,h):
    """the walls exactly as duct.run hands them to the card's solver, stopped just before it"""
    class Stop(Exception): pass
    got={}
    def Net(kind,*a,**k): got.update(kind=kind.copy(),cut=k["cut"]); raise Stop
    sys.modules["net"]=types.SimpleNamespace(Net=Net); os.environ["CLOSED"]="1"; import duct
    try: duct.run(W,case,h,1.,0.,6.,.05*h/.7)
    except Stop: pass
    return got["kind"],got["cut"],np.load(f"{W}/way_{h:g}.npz")["lo"],duct
def region(k,cut,lo,h,z0,W):
    """the duct's own air: from z0 to the fans' front planes. Where seams join it to the room, the chimneys or the warm side, the border lies at the smallest cut; its size is printed. Also: which faces are shut by a triangle"""
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import maximum_flow,breadth_first_order,connected_components; from scipy import ndimage as nd
    ax=[lo[a]+(np.arange(k.shape[a])+.5)*h for a in range(3)]; x,y,z=ax[0][:,None,None],ax[1][None,:,None],ax[2][None,None]; hs=(np.abs(x+27)<20.6)&(np.abs(z-394.5)<20.6)
    a=(k==0)&(z>z0)&~(hs&(np.abs(y)>23.4)&(np.abs(y)<37.4)); w=np.load(f"{W}/duct_wall.npz"); ws=tuple(w["shape"]); D0=np.unpackbits(w["air"],count=int(np.prod(ws))).reshape(ws).astype(bool); m=[np.floor((ax[b]-w["lo"][b])/.5).astype(int) for b in range(3)]; ok=[(m[b]>=0)&(m[b]<ws[b]) for b in range(3)]; D=np.zeros(k.shape,bool); D[np.ix_(*ok)]=D0[np.ix_(*[m[b][ok[b]] for b in range(3)])]
    chim=(x>-47.5)&(x<-11.4)&(np.abs(y)>35)&(z>414.5); src=a&((D&~chim&(z>252)&~(hs&(np.abs(y)>22.5)))|((x>26)&(x<36)&(np.abs(y)<20)&(z<276))); snk=a&~src&(nd.binary_dilation(k==255)|chim|((x>-46)&(x<-8)&(np.abs(y)>38)&(np.abs(y)<50)&(z>376)&(z<413))|((x<14)&(np.abs(y)<33)&(z>241)&(z<246)))
    I=np.full(k.shape,-1,np.int32); X=np.argwhere(a); I[a]=np.arange(len(X)); P,Q=[],[]; S=[np.zeros(k.shape,bool) for _ in range(3)]
    for d in range(3):
        c=np.zeros(3,int); c[d]=-1; far,_=cut(c,X); q=X.copy(); q[:,d]+=1; o=q[:,d]<k.shape[d]; j=np.full(len(X),-1); j[o]=I[tuple(q[o].T)]; op=(j>=0)&(far>=1.); S[d][tuple(X[(j>=0)&~op].T)]=True; P.append(np.flatnonzero(op)); Q.append(j[op])
    P,Q=np.concatenate(P),np.concatenate(Q); n=len(X); N=np.zeros(n,np.int32); s_,t_=src[a],snk[a]; f=~s_&~t_; nf=int(f.sum()); N[f]=np.arange(nf); N[s_]=nf; N[t_]=nf+1; p,q=N[P],N[Q]; u=p!=q; G=coo_matrix((np.ones(2*int(u.sum()),np.int32),(np.r_[p[u],q[u]],np.r_[q[u],p[u]])),(nf+2,nf+2)).tocsr(); r=maximum_flow(G,nf,nf+1,method="dinic"); R=(G-r.flow).tocsr(); R.data=(R.data>0).astype(np.int32); R.eliminate_zeros(); B=np.zeros(nf+2,bool); B[breadth_first_order(R,nf,return_predecessors=False)]=True; own=B[N]; print("seams of the duct in this grid, shut here: %.2f cm2 of cell faces"%(r.flow_value*h*h/100),flush=True)
    e=own[P]&own[Q]; _,L=connected_components(coo_matrix((np.ones(int(e.sum()),bool),(P[e],Q[e])),(n,n)),directed=False); big=np.bincount(L[own]).argmax(); M=np.zeros(k.shape,bool); M[a]=own&(L==big); return M,S,ax
def make(d,W,case,h=.7,left=.5,right=.5,z0=174.,n=16):
    import gap as g; k,cut,lo,duct=kinds(W,case,h); M,S,ax=region(k,cut,lo,h,z0,W); room=0
    for a in range(3):
        for t in(1,-1): room+=int((M&(np.roll(k,-t,a)==255)).sum())
    fan={s:M&((ax[1]*s>23.4-1.2*h)&(ax[1]*s<23.4+.2*h))[None,:,None]&(np.abs(ax[0]+27)<20.6)[:,None,None]&(np.abs(ax[2]-394.5)<20.6)[None,None] for s in(1,-1)}
    print("cells",int(M.sum()),"faces towards the room, taken as walls: %.2f cm2"%(room*h*h/100),"fan planes cm2",{s:round(float(f.any(1).sum()*h*h/100),2) for s,f in fan.items()},flush=True)
    idx=np.argwhere(M); a0=idx.min(0); b0=idx.max(0)+1; sl=tuple(slice(p,q) for p,q in zip(a0,b0)); m=M[sl]; X=np.stack(np.meshgrid(*[(lo[a]+(np.arange(a0[a],b0[a]+1))*h)*1e-3 for a in range(3)],indexing="ij"),-1); fs={s:f[sl] for s,f in fan.items()}
    def pt(axis,side,i,j,kk):
        nm=np.full(len(i),"wall",object); nm[(axis==2)&(side==0)&(np.asarray(kk)<=0)]="in"
        if axis==1:
            for s,name in((1,"left"),(-1,"right")):
                if side==(1 if s>0 else 0): c=np.asarray(j) if s<0 else np.asarray(j); c=np.clip(c,0,m.shape[1]-1); nm[fs[s][np.asarray(i),c,np.asarray(kk)]]=name
        return nm
    Xp,Qf,O,Ne,B=g.poly(X,m,pt)      # faces cut by a triangle become walls: taken out of the inner faces and given to the wall, once from each side
    ci=np.argwhere(m); ni=len(Ne); A=ci[O[:ni]]; D=ci[Ne]-A; d_=D.argmax(1); w=np.zeros(ni,bool)
    for a in range(3): q=d_==a; w[q]=S[a][sl][tuple(A[q].T)]
    parts=[]; end=ni
    for b,c,st in B: parts.append([b,O[st:st+c],Qf[st:st+c]])
    ow,qw=O[:ni][w],Qf[:ni][w]; nw=Ne[w]
    for r in parts:
        if r[0]=="wall": r[1]=np.r_[r[1],ow,nw]; r[2]=np.r_[r[2],qw,qw[:,::-1]]; o_=np.argsort(r[1],kind="stable"); r[1],r[2]=r[1][o_],r[2][o_]
    O2=[O[:ni][~w]]; Q2=[Qf[:ni][~w]]; B2=[]; at=int((~w).sum())
    for b,o,q in parts: B2.append((b,len(o),at)); at+=len(o); O2.append(o); Q2.append(q)
    g.save(d,(Xp,np.concatenate(Q2),np.concatenate(O2),Ne[~w],B2),{"in":"patch","left":"patch","right":"patch"}); area={b:c*h*h*1e-6 for b,c,_ in B2}; print("patches cm2",{b:round(v*1e4,2) for b,v in area.items()},"inner faces made walls by triangles",int(w.sum()))
    os.makedirs(d+"/0",exist_ok=True); os.makedirs(d+"/system",exist_ok=True); hd=lambda c,o:f"FoamFile {{ version 2.0; format ascii; class {c}; object {o}; }}\n"; wr=lambda p,s:open(d+"/"+p,"w").write(s); vl,vr=left*1e-3/area["left"],right*1e-3/area["right"]
    wr("0/U",hd("volVectorField","U")+f"dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {{ in {{ type pressureInletOutletVelocity; value uniform (0 0 0); }} left {{ type fixedValue; value uniform (0 {vl:.6g} 0); }} right {{ type fixedValue; value uniform (0 {-vr:.6g} 0); }} wall {{ type noSlip; }} }}\n")
    wr("0/p",hd("volScalarField","p")+"dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; boundaryField { in { type totalPressure; p0 uniform 0; value uniform 0; } left { type zeroGradient; } right { type zeroGradient; } wall { type zeroGradient; } }\n")
    wr("constant/transportProperties",hd("dictionary","transportProperties")+f"transportModel Newtonian; nu [0 2 -1 0 0 0 0] {NU};\n"); wr("constant/turbulenceProperties",hd("dictionary","turbulenceProperties")+"simulationType laminar;\n")
    wr("system/controlDict",hd("dictionary","controlDict")+'application simpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 1500; deltaT 1; writeControl timeStep; writeInterval 250; purgeWrite 2; writeFormat binary; writePrecision 8; runTimeModifiable false;\nfunctions { '+" ".join(f'{b} {{ type surfaceFieldValue; libs (fieldFunctionObjects); writeFields false; log true; writeControl timeStep; writeInterval 25; regionType patch; name {b}; operation areaAverage; fields (p); }} {b}Q {{ type surfaceFieldValue; libs (fieldFunctionObjects); writeFields false; log true; writeControl timeStep; writeInterval 25; regionType patch; name {b}; operation sum; fields (phi); }}' for b in("in","left","right"))+" }\n")
    wr("system/fvSchemes",hd("dictionary","fvSchemes")+"ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n")
    wr("system/fvSolution",hd("dictionary","fvSolution")+"solvers { p { solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.05; } U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.1; } } SIMPLE { consistent yes; nNonOrthogonalCorrectors 0; residualControl { p 1e-5; U 1e-5; } } relaxationFactors { equations { U 0.8; } fields { p 0.9; } }\n")
    wr("system/decomposeParDict",hd("dictionary","decomposeParDict")+f"numberOfSubdomains {int(n)}; method scotch;\n"); json.dump(dict(W=os.path.basename(W.rstrip('/')),case=case,h=h,left=left,right=right,z0=z0,cells=int(m.sum()),area_cm2={b:v*1e4 for b,v in area.items()}),open(d+"/case.json","w"))
def read(d):
    c=json.load(open(d+"/case.json")); o={}
    for b in("in","left","right"):
        for q in("","Q"):
            r=os.path.join(d,"postProcessing",b+q); t=[l.split() for f in sorted(os.listdir(r),key=float) for l in open(f"{r}/{f}/surfaceFieldValue.dat") if l[0]!="#"]; v=np.array([[float(x) for x in l] for l in t]); o[b+q]=v
    for b,f in(("left",c["left"]),("right",c["right"])):
        v=o[b]; u=f*1e-3/(c["area_cm2"][b]*1e-4); P=RHO*(v[-12:,1]+.5*u*u); print(json.dumps(dict(fan=b,total_pressure_lost_Pa=round(float(-P.mean()),1),swing_Pa=round(float(P.std()),2),steps=int(v[-1,0]))))
    print("flow in %.4f, out %.4f l/s"%(-o["inQ"][-1,1]*1e3,(o["leftQ"][-1,1]+o["rightQ"][-1,1])*1e3))
def card(f,z0=174.):
    """flow-weighted total pressure of the card's run in the first cells above z0 and just before each fan's front plane; flows by mass, at room density"""
    o=np.load(f); sh=tuple(o["shape"]); h=float(o["h"]); C=float(o["C"]); u=o["u"]; X=o["lo"]+(np.stack(np.unravel_index(o["idx"],sh),1)+.5)*h; r=1+u[:,3]/(RHO*C*C/3); P=u[:,3]+.5*RHO*(u[:,:3]**2).sum(1)
    def at(m,v): q=v[m]*r[m]; return float((P[m]*q).sum()/q.sum()),float(q.sum()*h*h*1e-3),float(m.sum()*h*h/100)
    a=at((X[:,2]>z0)&(X[:,2]<z0+h)&(X[:,0]>14)&(np.abs(X[:,1])<40),u[:,2]); print("z0 section: total pressure %.1f Pa, %.3f l/s, %.2f cm2"%a)
    for s,n in((1,"left"),(-1,"right")):
        y=X[:,1]*s; b=at((y>23.4-1.2*h)&(y<23.4-.2*h)&(np.abs(X[:,0]+27)<20.6)&(np.abs(X[:,2]-394.5)<20.6),u[:,1]*s); print(n,"fan: total pressure lost from z0 %.1f Pa, %.3f l/s, %.2f cm2"%(a[0]-b[0],b[1],b[2]))
if __name__=="__main__":
    a=sys.argv
    if a[1]=="make": make(a[2],a[3],a[4],**{k:float(v) for k,v in(t.split("=") for t in a[5:])})
    elif a[1]=="read": read(a[2])
    elif a[1]=="card": card(a[2])
