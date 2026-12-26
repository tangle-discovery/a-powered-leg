"""The gap over the main board alone, in 2D: total pressure lost against flow. OpenFOAM's icoFoam, laminar, as a cross-check of the whole duct's coarse grid, which has only two to three cells there.
   python slit.py make <folder> gap=1.5 q=6 cell=.25      gap in mm, q in 1e-3 m2/s (0.36 l/s over 60 mm is 6)
   python slit.py read <folder> ...
Shape squared off, from the solids of 3740dbd and the boards' owner: air from the ribs at x 28 between the plug sockets (top z 273.6 today, 272.2 with the gap at 4) and the ring (z 283); board and tray x 5.25 to 10 with their upper edge at 276.5 - gap; crosspiece x 4 to 8 (web=11: the thicker one on trial) down to z 276.5; behind it the open space down to z 255. Left out: rounded edges, motor leads, buzzer, the way past the corners. Nothing here has been built."""
import sys,os,json,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); RHO,NU=1.13,1.7e-5
def make(d,gap=1.5,q=6.,cell=.25,web=8.,turn=0,strip=0,box=0,blo=276.5,bhi=282.,bx=33.,wire=0):
    import gap as g
    x=np.arange(-12,28+cell/2,cell); z=np.arange(255,283+cell/2,cell); I,K=len(x)-1,len(z)-1; X=np.stack(np.meshgrid(x*1e-3,np.array([0.,1e-3]),z*1e-3,indexing="ij"),-1); cx,cz=(x[:-1]+cell/2)[:,None],(z[:-1]+cell/2)[None]
    solid=((cx>5.25)&(cx<10)&(cz<276.5-gap))|((cx>=10)&(cz<(273.5 if gap<3 else 272.25)))|((cx>4)&(cx<web)&(cz>276.5))
    if turn:      # the air rises out of the cooling plate (x 24 to 37) and turns to the rear under the ring; strip: screw strip in front of the web; box: plugs above the plate's outlet
        x=np.arange(-12,38+cell/2,cell); I=len(x)-1; cx=(x[:-1]+cell/2)[:,None]; X=np.stack(np.meshgrid(x*1e-3,np.array([0.,1e-3]),z*1e-3,indexing="ij"),-1); top=276.5-gap; solid=((cx>5.25)&(cx<24)&(cz<top))|((cx>37)&(cz>0))|((cx>4)&(cx<web)&(cz>276.5))|(bool(strip)&(cx>=web)&(cx<19)&(cz>277)&(cz<282))|(bool(box)&(cx>24)&(cx<bx)&(cz>blo)&(cz<bhi))|(bool(wire)&(cx>34)&(cx<37)&(cz>wire)&(cz<wire+3))
    M=~solid[:,None,:]
    def pt(ax,side,i,j,k):
        n=np.full(len(i),"sides" if ax==1 else "wall",object); 
        if not turn: n[(ax==0)&(np.asarray(i)>=I-1)&(side==1)]="in"
        b=(ax==2)&(side==0)&(np.asarray(k)<=0); n[b]="out"
        if turn: n[b&(x[np.minimum(np.asarray(i),I)]>15)]="in"
        return n
    os.makedirs(d+"/0",exist_ok=True); os.makedirs(d+"/system",exist_ok=True); g.save(d,g.poly(X,M,pt),dict(sides="empty",**{"in":"patch","out":"patch"}))
    h=13e-3 if turn else (~solid[-1]).sum()*cell*1e-3; ub=q*1e-3/h; vmax=2.2*q/gap; dt=float("%.1g"%(.5*cell*1e-3/vmax)); T=.08*6/max(q,3); hd=lambda c,o:f"FoamFile {{ version 2.0; format ascii; class {c}; object {o}; }}\n"
    W=lambda p,s:open(d+"/"+p,"w").write(s)
    W("0/U",hd("volVectorField","U")+f"dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {{ in {{ type fixedValue; value uniform ({f"0 0 {ub:.6g}" if turn else f"{-ub:.6g} 0 0"}); }} out {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }} wall {{ type noSlip; }} sides {{ type empty; }} }}\n")
    W("0/p",hd("volScalarField","p")+"dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; boundaryField { in { type zeroGradient; } out { type fixedValue; value uniform 0; } wall { type zeroGradient; } sides { type empty; } }\n")
    W("constant/transportProperties",hd("dictionary","transportProperties")+f"nu [0 2 -1 0 0 0 0] {NU};\n")
    W("system/controlDict",hd("dictionary","controlDict")+f"application icoFoam; startFrom startTime; startTime 0; stopAt endTime; endTime {T:g}; deltaT {dt:g}; writeControl runTime; writeInterval {T/20:g}; purgeWrite 9; writeFormat ascii; writePrecision 8; timePrecision 9; runTimeModifiable false;\n")
    W("system/fvSchemes",hd("dictionary","fvSchemes")+"ddtSchemes { default backward; } gradSchemes { default Gauss linear; } divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); } laplacianSchemes { default Gauss linear orthogonal; } interpolationSchemes { default linear; } snGradSchemes { default orthogonal; }\n")
    W("system/fvSolution",hd("dictionary","fvSolution")+"solvers { p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.02; } pFinal { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0; } U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; } } PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; }\n")
    json.dump(dict(gap=gap,q=q,web=web,turn=turn,strip=strip,box=box,blo=blo,bhi=bhi,bx=bx,wire=wire,cell=cell,cells=int(M.sum()),dt=dt,T=T,cx=cx.ravel().tolist(),cz=cz.ravel().tolist()),open(d+"/case.json","w")); np.save(d+"/M.npy",M[:,0,:]); print(d,int(M.sum()),"cells dt",dt,"steps",round(T/dt))
def field(p,n):
    s=open(p).read(); s=s[s.index("internalField"):]; s=s[s.index("(")+1:]; b=s[:s.index("\n)\n")]; return np.array(b.replace("(","").replace(")","").split(),float).reshape(n,-1)
def read(d):
    """lost: total pressure by flow at x 20 less the static pressure of the open space behind (its speed is lost there), mean and swing over the last writings"""
    c=json.load(open(d+"/case.json")); M=np.load(d+"/M.npy"); n=int(M.sum()); cx,cz=np.array(c["cx"]),np.array(c["cz"]); ts=sorted([t for t in os.listdir(d) if t.replace(".","",1).isdigit() and float(t)>0],key=float); R=[]
    for t in ts:
        U,p=field(f"{d}/{t}/U",n),field(f"{d}/{t}/p",n)[:,0]; F=np.zeros(M.shape+(3,)); F[M]=np.c_[U[:,0],U[:,2],p]; tot=RHO*(F[...,2]+.5*(F[...,0]**2+F[...,1]**2)); i=np.argmin(abs(cx-20)); w=-F[i,:,0]*M[i]; j=np.argmin(abs(cz-266)); wt=F[:,j,1]*M[:,j]*(cx>15); T0=(tot[:,j]*wt).sum()/wt.sum() if c.get("turn") else (tot[i]*w).sum()/w.sum(); k=np.argmin(abs(cz-262)); g=np.argmin(abs(cx-6)); R.append([T0,RHO*F[:,k,2][M[:,k]&(cx<4)].mean(),-(F[g,:,0]*M[g]).sum()*c["cell"],np.abs(F[...,0]).max()])
    R=np.array(R); D=R[:,0]-R[:,1]; o=dict(gap=c["gap"],q=c["q"],web=c["web"],**{k:c[k] for k in("turn","strip","box","blo","bx","wire") if c.get(k)},cell=c["cell"],lost_Pa=round(float(D.mean()),2),swing_Pa=round(float(D.std()),2),off_percent=round(float(100*(R[:,2].mean()/c["q"]-1)),2),fastest=round(float(R[:,3].mean()),1),k_on_the_mean_speed=round(float(D.mean()/(.5*RHO*(c["q"]/c["gap"])**2)),2)); print(json.dumps(o),flush=True); return o
if __name__=="__main__":
    a=sys.argv
    if a[1]=="make": make(a[2],**{k:float(v) for k,v in(t.split("=") for t in a[3:])})
    else: [read(d) for d in a[2:]]
