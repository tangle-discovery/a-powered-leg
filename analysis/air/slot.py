"""One short narrow slot, flat, both codes on the same cells: 1.5 mm high, 4.5 long, between two spaces 10.5 high; 7.5e-3 m2/s (5 m/s in the slot). Which code loses the pressure rightly with 2, 3, 4 cells across? Asked on 25 December, when the card gave the leg half the flow OpenFOAM gave on the same cells.
   slot.py card <mesh mm>                                                on one card, in a folder with net.py
   slot.py make <folder> <mesh mm>; foam icoFoam; slot.py read <folder>  in a folder with gap.py
   The card's runs are complete; OpenFOAM's finest mesh, 12 cells, was stopped before its end. Results: check.json, narrow_slot"""
import sys,os,json,numpy as np
RHO,NU=1.13,1.7e-5; GAP,LONG,Q_=1.5,4.5,7.5e-3; X0,X1,Z1=-36.,LONG+12,10.5
def solid(h):
    x=X0+(np.arange(round((X1-X0)/h))+.5)*h; z=(np.arange(round(Z1/h))+.5)*h; s=((x>0)&(x<LONG))[:,None]&~((z>4.5)&(z<4.5+GAP))[None]; return x,z,s
def judge(h,x,z,s,u,w,p,**k):
    """u along x (flow runs to -x), p Pa. Loss: total pressure by flow at x 10 less the total by flow at x -24 and less the static there"""
    A=~s; f=lambda at:np.argmin(abs(x-at)); tot=p+.5*RHO*(u*u+w*w); i,j,m=f(LONG+5.5),f(-24.),f(LONG/2); by=lambda F,a:float((F[a]*-u[a])[A[a]].sum()/(-u[a])[A[a]].sum()); T0=by(tot,i); V=Q_/(GAP*1e-3); q=.5*RHO*V*V
    print(json.dumps(dict(h=h,slot_long=LONG,cells_across=round(GAP/h,2),flow_off_pct=round(float(100*((-u[m][A[m]]).sum()*h*1e-3/Q_-1)),2),lost_to_total=round(T0-by(tot,j),2),lost_to_static=round(T0-float(p[j][A[j]].mean()),2),K=round((T0-by(tot,j))/q,3),fastest=round(float(np.abs(u).max()),2),flux_mean_in_slot=round(float((u[m][A[m]]**2).sum()/-u[m][A[m]].sum()),2),p_least_most=[round(float(p[A].min()),1),round(float(p[A].max()),1)],**k)),flush=True)
def card(h,ny=6):
    import net; vtop=6.; ul=.05*max(h,.7)/.7 if h>=.7 else .05; dt=ul*h*1e-3/vtop; C=h*1e-3/dt; x,z,s=solid(h); k=np.repeat(s.astype(np.uint8)[:,:,None],ny,2); k=np.pad(k,((0,0),(1,1),(0,0)),constant_values=1); zone=np.zeros(k.shape,np.uint8); zone[-1]=201; U=np.zeros(k.shape+(3,),np.float32); zz=(np.arange(k.shape[1])-.5)*h; U[-1,:,:,0]=-(Q_/(Z1*1e-3)/C*6*(zz/Z1)*(1-zz/Z1))[:,None]; U[k>0]=0
    A=net.Net(k,NU*dt/(h*1e-3)**2,NU*dt/(h*1e-3)**2/.71,[],zone=zone,uin=U,loop=True); m=np.zeros((A.n,4),np.float32); m[:,0]=np.repeat(np.pad(np.where(s,0,-Q_/((~s).sum(1)*h*1e-3)[:,None]/C),((0,0),(1,1)))[:,:,None],ny,2)[A.air]; A.begin(m,np.zeros((1,A.n),np.float32)); T=.12; n=int(T/dt)
    A.go(n//2); 
    for r in range(3): A.clear(); A.go(n//3,add=10); F,_=A.field(); G=np.zeros(k.shape+(4,)); G[A.air]=F; G=G.mean(2)[:,1:-1]; judge(h,x,z,s,G[...,0]*C,G[...,1]*C,G[...,3]*RHO*C*C/3,code="card",nu_lattice=round(NU*dt/(h*1e-3)**2,6),put_back=A.saved.tolist())
def make(d,h):
    import gap as g; x,z,s=solid(h); I,K=s.shape; xe,ze=(X0+np.arange(I+1)*h)*1e-3,np.arange(K+1)*h*1e-3; X=np.stack(np.meshgrid(xe,np.array([0.,1e-3]),ze,indexing="ij"),-1); M=~s[:,None,:]
    def pt(ax,side,i,j,k):
        n=np.full(len(i),"sides" if ax==1 else "wall",object); i=np.asarray(i); n[(ax==0)&(side==1)&(i>=I-1)]="in"; n[(ax==0)&(side==0)&(i<=0)]="out"; return n
    os.makedirs(d+"/0",exist_ok=True); os.makedirs(d+"/system",exist_ok=True); os.makedirs(d+"/constant",exist_ok=True); g.save(d,g.poly(X,M,pt),dict(sides="empty",**{"in":"patch","out":"patch"})); hd=lambda c,o:f"FoamFile {{ version 2.0; format ascii; class {c}; object {o}; }}\n"; W=lambda p,t:open(d+"/"+p,"w").write(t); ub=Q_/(Z1*1e-3); b=open(d+"/constant/polyMesh/boundary").read(); 
    prof="\n".join("(%.6g 0 0)"%(-ub*6*(t/Z1)*(1-t/Z1)) for t in z)
    W("0/U",hd("volVectorField","U")+f"dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {{ in {{ type fixedValue; value nonuniform List<vector> {len(z)}\n(\n{prof}\n)\n; }} out {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }} wall {{ type noSlip; }} sides {{ type empty; }} }}\n"); W("0/p",hd("volScalarField","p")+"dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; boundaryField { in { type zeroGradient; } out { type fixedValue; value uniform 0; } wall { type zeroGradient; } sides { type empty; } }\n")
    W("constant/transportProperties",hd("dictionary","transportProperties")+f"transportModel Newtonian; nu [0 2 -1 0 0 0 0] {NU};\n"); W("constant/turbulenceProperties",hd("dictionary","turbulenceProperties")+"simulationType laminar;\n"); dt=float("%.1g"%(.4*h*1e-3/12)); T=.12
    W("system/controlDict",hd("dictionary","controlDict")+f"application icoFoam; startFrom startTime; startTime 0; stopAt endTime; endTime {T:g}; deltaT {dt:g}; writeControl runTime; writeInterval {T/20:g}; purgeWrite 10; writeFormat ascii; writePrecision 8; timePrecision 9; runTimeModifiable false;\n")
    W("system/fvSchemes",hd("dictionary","fvSchemes")+"ddtSchemes { default backward; } gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; } divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); } laplacianSchemes { default Gauss linear orthogonal; } interpolationSchemes { default linear; } snGradSchemes { default orthogonal; }\n")
    W("system/fvSolution",hd("dictionary","fvSolution")+"solvers { p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.02; } pFinal { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0; } U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; } } PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; }\n"); open(d+"/h","w").write(str(h))
def field(p,n):
    s=open(p).read(); s=s[s.index("internalField"):]; s=s[s.index("(")+1:]; return np.array(s[:s.index("\n)\n")].replace("(","").replace(")","").split(),float).reshape(n,-1)
def read(d):
    h=float(open(d+"/h").read()); x,z,s=solid(h); n=int((~s).sum()); ts=sorted([t for t in os.listdir(d) if t.replace(".","",1).isdigit() and float(t)>0],key=float); u,w,p=[np.zeros(s.shape) for _ in range(3)]
    for t in ts: U,P=field(f"{d}/{t}/U",n),field(f"{d}/{t}/p",n)[:,0]; u[~s]+=U[:,0]/len(ts); w[~s]+=U[:,2]/len(ts); p[~s]+=P*RHO/len(ts)
    judge(h,x,z,s,u,w,p,code="OpenFOAM",writings=len(ts))
if __name__=="__main__": a=sys.argv; card(float(a[2])) if a[1]=="card" else make(a[2],float(a[3])) if a[1]=="make" else read(a[2])
