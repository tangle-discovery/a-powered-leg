"""python analysis/leg2/bar_fe.py [folder with bridge.brep] [-j N]     the spring bridge under a steel cross bar whose ends stand in windows of the two aluminium frames: bridge, bar, frame wall and washer in contact, half model (y > 0), CalculiX.
The wall is held at its upper and lower rim, and both rims are turned together by TILT degrees (from the frame's own solve, all of it outwards at the top): the wall leans, the bar's end has to find its place. Friction left out. Writes bar_fe.json. Nothing has been built."""
import sys,os; sys.argv=[q for q in sys.argv]
from ankle_fe import *
import gmsh      # drawn without the 0.1 of play above the bar: it only shifts the whole, all parts touch from the start
D=next((q for q in sys.argv[1:] if os.path.isdir(q)),H+"ankle_fe"); E_=os.environ.get
X0,X1,Z0_,Z1_=[float(v) for v in E_("BAR","-5,10,170.5,180.5").split(",")]; RC_=float(E_("BAR_R",3.)); CR=float(E_("BAR_CROWN",60.)); PLAY=float(E_("PLAY",.1)); XM=(X0+X1)/2; YM=float(E_("WALL_Y",28.9)); TH=float(E_("WALL_T",6.6)); SL=atan(2.4/15); YA,YB=YM-TH/2,YM+TH/2; YC=YM+float(E_("CREST",0.)); YE=YB-.9; across=lambda X:YM+(X[:,1]-YM)*cos(SL)+(X[:,0]-XM)*sin(SL); SHOE=float(E_("SHOE",0)); SEAT=int(E_("SEAT",0)); LIP=float(E_("LIP",.6)); RW=float(E_("WIN_R",0)) or RC_+PLAY/2
TILT=dict(toe_walking=.3,stumble=.7,toe_proof=.8,toe_ultimate=1.6); WB=N["WB"]; O=np.array([PAX*CU,0,Z0+PAX*SU]); U=np.array([-SU,0,CU]); CASE=tuple(E_("CASE","toe_walking,stumble,toe_proof,toe_ultimate").split(",")); PLASTIC="--plastic" in sys.argv; SZ=[float(v) for v in E_("SIZES","2.4,1.5,.95").split(",")]
# (young, poisson, yield, break with its strain)
HARD=(206e3,.3,"1300.,0.\n1450.,.06")      # 42CrMo4 or a like steel hardened and tempered to about 45 HRC: assumed, no sheet opened
LIFE_HARD=(lambda a,su:round(2/(1/a+1/su)))(700*4.51*1450**-.265*.814*.9,1450)      # five million times from nothing: smooth amplitude 700 (textbook ceiling for steels), the factors of analysis/leg2/allow.py, Goodman; all assumed
MAT=dict(bridge=(114e3,.34,"828.,0.\n895.,.08") if E_("BRIDGE")=="ti" else HARD,bar=HARD,wall=(71e3,.33,"503.,0.\n572.,.09"),washer=(206e3,.3,None))
if SHOE: MAT=dict(bridge=MAT["bridge"],bar=MAT["bar"],wall=MAT["wall"],shoe=(206e3,.3,"1100.,0.\n1300.,.05"),washer=MAT["washer"])      # hard steel plate bonded over the whole upper face of the window; no slip between it and the aluminium
def bodies(h):
    X=[];E=[];mat=[];n0=0; o=gmsh.option.setNumber
    for part in MAT:
        gmsh.initialize(); o("General.Terminal",0); o("General.NumThreads",J); gmsh.model.add(part); g=gmsh.model.occ; half=lambda v:g.intersect(v,[(3,g.addBox(-60,0,100,140,60,140))])
        if part=="bridge": half([q for q in g.importShapes(D+"/bridge.brep") if q[0]==3])
        elif part=="bar":
            a=g.addRectangle(X0,Z0_,0,X1-X0,Z1_-Z0_,-1,RC_); g.rotate([(2,a)],0,0,0,1,0,0,pi/2); v=[q for q in g.extrude([(2,a)],0,YE+6,0) if q[0]==3]; k=g.addBox(X0-20,-60,Z0_-5,X1-X0+40,YE+60,30); g.rotate([(3,k)],XM,YM,0,0,0,1,-SL); v,_=g.intersect(v,[(3,k)])
            if CR>0:                                                            # crown: the end's upper face is part of a cylinder about x, crest at y YC
                c=g.addCylinder(X0-9,YC,Z1_-CR,X1-X0+18,0,0,CR); b=g.addBox(X0-9,-60,Z0_-1,X1-X0+18,YA+60-.8,30); u_,_=g.fuse([(3,c)],[(3,b)]); g.rotate(u_,XM,YM,0,0,0,1,-SL); g.intersect(v,u_)
        elif part=="wall":
            a=g.addBox(X0-14,YA,Z0_-14,X1-X0+28,YB-YA,Z1_-Z0_+30); w_=g.addRectangle(X0-PLAY,Z0_-PLAY,0,X1-X0+2*PLAY,Z1_-Z0_+PLAY+SHOE,-1,RW); g.rotate([(2,w_)],0,0,0,1,0,0,pi/2); g.translate([(2,w_)],0,YA-6,0); q=[t for t in g.extrude([(2,w_)],0,YB-YA+12,0) if t[0]==3]; g.rotate([(3,a)],XM,YM,0,0,0,1,-SL); g.cut([(3,a)],q); g.synchronize()
            e=[q[1] for q in gmsh.model.getEntities(1) if (lambda b:(lambda c:any(abs(across(np.array([c]))[0]-y)<2e-2 for y in(YA,YB)))(gmsh.model.occ.getCenterOfMass(1,q[1])) and b[0]>X0-1 and b[3]<X1+1 and b[2]>Z0_-1 and b[5]<Z1_+SHOE+1)(gmsh.model.getBoundingBox(*q))]; g.fillet([q[1] for q in g.getEntities(3)],e,[LIP])
        elif part=="shoe":
            a=g.addBox(X0-14,YA,Z1_,X1-X0+28,YB-YA,SHOE+1); w_=g.addRectangle(X0-PLAY,Z0_-PLAY,0,X1-X0+2*PLAY,Z1_-Z0_+PLAY+SHOE,-1,RW); g.rotate([(2,w_)],0,0,0,1,0,0,pi/2); g.translate([(2,w_)],0,YA-6,0); q=[t for t in g.extrude([(2,w_)],0,YB-YA+12,0) if t[0]==3]; g.rotate([(3,a)],XM,YM,0,0,0,1,-SL); g.intersect([(3,a)],q)
        else:
            a=g.cut([(3,g.addCylinder(0,0,WB-2,0,0,2,16.2))],[(3,g.addCylinder(0,0,WB-3,0,0,4,3.1))])[0]; g.fragment(a,[(3,g.addCylinder(0,0,WB-2.5,0,0,.5,8.05))]); g.remove([q for q in g.getEntities(3) if g.getCenterOfMass(*q)[2]<WB-2.01],recursive=False); g.rotate(g.getEntities(3),0,0,0,0,1,0,-radians(N["FI"])); g.translate(g.getEntities(3),*O); half(g.getEntities(3))
        g.synchronize(); o("Mesh.MeshSizeMax",h*(1.6 if part=="wall" else .6 if part=="shoe" else 1.)); o("Mesh.MeshSizeMin",h/8); o("Mesh.MeshSizeFromCurvature",8+8/h if part=="bridge" else 6+6/h); o("Mesh.Algorithm3D",1); o("Mesh.ElementOrder",2); o("Mesh.SecondOrderLinear",0 if part=="bridge" else 1); o("Mesh.HighOrderOptimize",1 if part=="bridge" else 0)
        if part!="washer":
            f=gmsh.model.mesh.field; k=[]
            for z,ya,yb in((Z1_+(SHOE if part=="wall" else 0),YA-2,YB+2),(Z0_,14.,20.)):
                if part in("wall","shoe") and z==Z0_: continue
                b=f.add("Box"); [f.setNumber(b,a,q) for a,q in dict(VIn=h/3.5,VOut=h*(1.6 if part=="wall" else 1.),XMin=X0-.6,XMax=X1+.6,YMin=ya,YMax=yb,ZMin=z-.8,ZMax=z+.8,Thickness=3*h).items()]; k.append(b)
            m=f.add("Min"); f.setNumbers(m,"FieldsList",k); f.setAsBackgroundMesh(m)
        gmsh.model.mesh.generate(3); t,x,_=gmsh.model.mesh.getNodes(); m=np.zeros(int(t.max())+1,int); m[t.astype(int)]=np.arange(len(t)); xx=x.reshape(-1,3); e=m[gmsh.model.mesh.getElementsByType(11)[1].astype(int)].reshape(-1,10)[:,[0,1,2,3,4,5,6,7,9,8]]; gmsh.finalize()
        "-v" in sys.argv and say("   ",part,len(e),xx.min(0).round(1).tolist(),xx.max(0).round(1).tolist(),round(time.time()%10000)); u=np.unique(e); k=np.full(len(xx),-1); k[u]=np.arange(len(u))+n0; X.append(xx[u]); E.append(k[e]); mat+=[part]*len(e); n0+=len(u)
    X=np.concatenate(X); E=np.concatenate(E); mat=np.array(mat); FC=np.array([[0,1,2,4,5,6],[0,3,1,7,8,4],[1,3,2,8,9,5],[2,3,0,9,7,6]]); al=E[:,FC].reshape(-1,6); el=np.repeat(np.arange(len(E)),4); fn=np.tile(np.arange(1,5),len(E)); _,ix,ct=np.unique(np.sort(al[:,:3],1),axis=0,return_index=True,return_counts=True); k=ix[ct==1]
    F=al[k].copy(); P=X[F[:,:3]]; c=X[E[el[k],:4]].mean(1); w=np.einsum("ij,ij->i",np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]),P.mean(1)-c)<0; F[w]=F[w][:,[0,2,1,5,4,3]]; return X,E,mat,F,el[k],fn[k]
def once(tag,h,cases,plastic):
    X,E,mat,F,fe,fn=bodies(h); P=X[F[:,:3]]; c=P.mean(1); n=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]); A=np.linalg.norm(n,axis=1)/2; n/=2*A[:,None]; fm=mat[fe]; q=c-O; hh=q@U; rad=np.linalg.norm(q-hh[:,None]*U,axis=1); nu=n@U
    zt=X[E[mat=="bridge"]][...,2].max(); inx=(c[:,0]>X0-1)&(c[:,0]<X1+1)
    S=dict(BRT=(fm=="bridge")&(c[:,2]>zt-.5)&(n[:,2]>.9),BAL=(fm=="bar")&(c[:,2]<Z0_+1.)&(n[:,2]<-.5)&(c[:,1]<20.5),BAT=(fm=="bar")&(c[:,2]>Z1_-1.5)&(n[:,2]>.5)&(c[:,1]>YA-3),WAL=(fm=="wall")&inx&(c[:,2]>Z1_+SHOE-2)&(c[:,2]<Z1_+SHOE+1.)&(n[:,2]<-.3),BSE=(fm=="bridge")&(abs(hh-WB)<.03)&(nu<-.99)&(rad<17.7),WTO=(fm=="washer")&(abs(hh-WB)<.03)&(nu>.99))
    if SHOE: S['SHU']=(fm=="shoe")&(n[:,2]<-.9); S['SHO']=(fm=="shoe")&(n[:,2]>.05)
    ps=(fm=="washer")&(abs(hh-WB+2)<.03)&(nu<-.99)&(rad<8.05); FP=F[ps]; ar=A[ps].sum(); L={k:push(X,FP,lambda c_,n_:np.ones(len(c_),bool),lambda q_,n_,f=CASES[k]/2:np.tile(U*f/ar,(len(q_),1))) for k in cases}
    nd={k:np.isin(np.arange(len(X)),np.unique(E[mat==k])) for k in MAT}; rim=np.unique(F); hole=nd["bridge"]&(X[:,1]>16)&(np.hypot(abs(X[:,0])-7.5,X[:,2]-162.5)<3.3)&np.isin(np.arange(len(X)),rim)
    held=np.where(nd["wall"]&((X[:,2]<Z0_-13.99)|(X[:,2]>Z1_+15.99)))[0]; zm=Z1_; f=f"{W}/{tag}"; t0=time.time(); ne=len(E); sp=[(np.where(nd[k])[0][::max(1,nd[k].sum()//40)],d) for k,d in(("bridge",3),("bar",3),("bar",1),("washer",3),("washer",1))+((("shoe",3),("shoe",1),("shoe",2)) if SHOE and SEAT else ())]
    with open(f+".inp","w") as o:
        w=lambda q_:o.write(q_+"\n"); w("*NODE,NSET=NALL"); np.savetxt(o,np.c_[np.arange(1,len(X)+1),X],fmt="%d,%.8g,%.8g,%.8g")
        for k in MAT: w(f"*ELEMENT,TYPE=C3D10,ELSET=E{k}"); a=np.where(mat==k)[0]; np.savetxt(o,np.c_[a+1,E[a]+1],fmt="%d",delimiter=",")
        for i,(nn,d) in enumerate(sp): w(f"*ELEMENT,TYPE=SPRING1,ELSET=SP{i}"); o.writelines(f"{ne+1+a},{b+1}\n" for a,b in enumerate(nn)); ne+=len(nn); w(f"*SPRING,ELSET=SP{i}\n{d}\n1.")
        for k,v in S.items(): assert v.any(),k; w(f"*SURFACE,NAME={k},TYPE=ELEMENT"); o.writelines(f"{e+1},S{a}\n" for e,a in zip(fe[v],fn[v]))
        for k,(e,a,pl) in MAT.items(): w(f"*MATERIAL,NAME=M{k}\n*ELASTIC\n{e},{a}"); plastic and pl and w("*PLASTIC\n"+pl); w(f"*SOLID SECTION,ELSET=E{k},MATERIAL=M{k}")
        w("*SURFACE INTERACTION,NAME=I1\n*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n3.E6\n*CONTACT PAIR,INTERACTION=I1,TYPE=SURFACE TO SURFACE,ADJUST=.002\nWTO,BSE\n*CONTACT PAIR,INTERACTION=I1,TYPE=SURFACE TO SURFACE,ADJUST=.002\nBAL,BRT\nBAT,"+("SHU\n*TIE,NAME=T1,POSITION TOLERANCE=.3\nSHO,WAL" if SHOE and not SEAT else "SHU\n*SURFACE INTERACTION,NAME=I2\n*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n3.E5\n*FRICTION\n.2,3.E4\n*CONTACT PAIR,INTERACTION=I2,TYPE=SURFACE TO SURFACE,ADJUST=.01\nSHO,WAL" if SHOE else "WAL")+"\n*BOUNDARY")
        o.writelines(f"{b+1},2\n" for b in np.where(abs(X[:,1])<1e-5)[0]); o.writelines(f"{b+1},1\n" for b in np.where(hole)[0]); o.writelines(f"{b+1},1\n" for b in held)
        for i,(k,g) in enumerate(L.items()):
            w("*STEP,INC=400\n*STATIC\n.25,1.,1e-6,.4\n*BOUNDARY"); th=radians(TILT.get(k,.3)); o.writelines(f"{b+1},2,2,{th*(X[b,2]-zm):.7g}\n{b+1},3,3,{-th*(X[b,1]-YC):.7g}\n" for b in held); w("*CLOAD,OP=NEW"); i_,j_=np.nonzero(g); o.writelines(f"{x+1},{y+1},{g[x,y]:.8g}\n" for x,y in zip(i_,j_)); w("*NODE FILE,FREQUENCY=999\nU,RF\n*EL FILE,FREQUENCY=999\nS"+(",PEEQ" if plastic else "")+"\n*END STEP")
    r=subprocess.run(["ccx",tag],cwd=W,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=str(J),CCX_NPROC_EQUATION_SOLVER=str(J)))
    if "*ERROR" in r.stdout or "Job finished" not in r.stdout: raise SystemExit("ccx stopped: "+r.stdout[-1500:]+r.stderr[-300:])
    out=read(f+".frd",len(X)); fr=[];pe=[];cur=None
    for l in open(f+".frd"):
        if l.startswith(" -4"): cur={"FORC":fr,"PE":pe}.get(l.split()[1]); cur is not None and cur.append(np.zeros((len(X),3)))
        elif l.startswith(" -1") and cur is not None: m=1 if cur is pe else 3; cur[-1][int(l[3:13])-1,:m]=[float(l[13+12*i:25+12*i]) for i in range(m)]
        elif l.startswith(" -3"): cur=None
    [os.remove(f+x) for x in(".frd",".inp",".dat") if os.path.exists(f+x)]; say(f"    {tag}: {len(X)} nodes, {time.time()-t0:.0f} s"); R_={}
    for i,k in enumerate(L):
        u,s=out[2*i],out[2*i+1]; m=mises(s); t=pull(s); e=dict(size=h,nodes=len(X),put_on_half_N=round(float(L[k][:,2].sum())),wall_carries_N=round(float(-fr[i][held,2].sum())) if fr else None)
        seat=X[:,2]>Z1_-1.6; low=X[:,2]<Z0_+1.6; zones=dict(bridge=nd["bridge"]&(X[:,2]<zt-1.6)&~(np.hypot(abs(X[:,0])-7.5,X[:,2]-162.5)<4.3),bridge_seat=nd["bridge"]&(X[:,2]>=zt-1.6),bar_mid=nd["bar"]&(X[:,1]<16)&~low,bar_end=nd["bar"]&(X[:,1]>=16)&seat,bar_low=nd["bar"]&low,bar_flank=nd["bar"]&~low&~seat&(X[:,1]>=16),window=nd["wall"]&(X[:,2]>Z0_-4)&(X[:,2]<Z1_+SHOE+4),**(dict(shoe=nd["shoe"]) if SHOE else {}))
        for z,v in zones.items():
            for q_,a in(("mises",m),("pull",t)): j=int(np.where(v,a,-1e9).argmax()); e[z+"_"+q_]=round(float(a[j])); e[z+"_"+q_+"_at"]=X[j].round(1).tolist()
        v=nd["wall"]&(abs(X[:,2]-Z1_-SHOE)<.02)&(across(X)>YA+LIP+.1)&(across(X)<YB-LIP-.1); j=np.where(v)[0]; pr=-s[j,2]; e["window_pressure"]=round(float(pr.max())); e["pressure_at"]=X[j[pr.argmax()]].round(1).tolist(); e["pressure_centre_from_wall_middle"]=round(float((np.maximum(pr,0)*(across(X[j])-YM)).sum()/max(np.maximum(pr,0).sum(),1e-9)),2)
        j=np.where(nd["bar"]&(X[:,2]>Z1_-.02)&(abs(across(X)-YC)<.4))[0]; k_=np.where((nd["shoe"] if SHOE else nd["wall"])&(abs(X[:,2]-Z1_)<.02)&(abs(across(X)-YC)<.6))[0]; e["slide_y_mm"]=round(float(u[j,1].mean()-u[k_,1].mean()),4) if len(j) and len(k_) else None; mid=nd["bar"]&(X[:,1]<.5); e["bar_middle_moves"]=round(float(u[mid,2].mean()),3)
        if SHOE:                                                                # does the seat stay shut and still: shoe's top against the aluminium above it
            from scipy.spatial import cKDTree
            a=np.where(nd["shoe"]&(abs(X[:,2]-Z1_-SHOE)<.02))[0]; b=np.where(nd["wall"]&(abs(X[:,2]-Z1_-SHOE)<.02))[0]; d,j=cKDTree(X[b]).query(X[a],k=3); wt=1/(d+1e-6); wt/=wt.sum(1)[:,None]; du=u[a]-np.einsum("ij,ijk->ik",wt,u[b[j]]); ok=d.min(1)<1.2; e["seat_opens_mm"]=round(float(-du[ok,2].min()),4); e["seat_slips_mm"]=round(float(np.linalg.norm(du[ok,:2],axis=1).max()),4)
        if plastic: e.update({f"{k_}_plastic_percent":round(100*float(pe[i][nd[k_],0].max()),3) for k_ in("bridge","bar","wall")})
        R_[k]=e; say("  ",k,json.dumps(e))
    return R_
if __name__=="__main__":
    say("force on the washer, N:",{k:round(CASES[k]) for k in CASE}); al=dict(bridge=round(for_life("ti")) if E_("BRIDGE")=="ti" else LIFE_HARD,bar=LIFE_HARD,wall=round(for_life("al"))); res={}
    for i,h in enumerate(SZ):
        for k,e in once(f"bar{'p' if PLASTIC else ''}_{i}",h,CASE,PLASTIC).items(): res.setdefault(k,[]).append(e)
        json.dump(dict(what=__doc__.split("\n")[1],bar=[X0,X1,Z0_,Z1_],corner=RC_,crown=CR,crest_from_wall_middle=YC-YM,play=PLAY,shoe=SHOE,mouth_edge=LIP,window_corner=RW,tilt_deg=TILT,allowed_5_million=al,plastic=PLASTIC,cases=res),open(H+("bar_fe_plastic.json" if PLASTIC else "bar_fe.json"),"w"),indent=1)
