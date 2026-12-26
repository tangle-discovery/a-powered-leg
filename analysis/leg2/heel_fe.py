"""python analysis/leg2/heel_fe.py     the heel spring as rubber: bonded to both steel ends, large strain, near-incompressible, own contact in the ring's groove and at its bulge. CalculiX, half model (y >= 0).
The push stands at the end of the foot blade, 60 behind the ankle (HEEL_X), at 970, 1380 and 4318 N, upright and slanted backwards. A push from the side is not in it. Shape, stiffness, height, bosses, meshes: environment variables HEEL_SHAPE, HEEL_G, HEEL_H, HEEL_UP, MESHES, LAWS.
Rubber: cast polyurethane, 80 Shore A, shear modulus 3.2 N/mm2 (a maker's table seen in a search, not opened). Two laws: NEO (no softening) and YEOH (softens, then stiffens late).
Life: N = 100000 / g^5, g the largest shear strain (Gent, Chang, Leung 1993, for soft natural rubber, read only in a search result): five million steps allow g 0.46. Used for polyurethane too: an assumption.
Writes heel_run.json; heel_fe.json holds the finalists, heel_curve.json force against travel for the walker."""
import sys,os,json,time,subprocess,numpy as np
from math import *
H=os.path.dirname(os.path.abspath(__file__))+"/"; W=os.path.expanduser(os.environ.get("FE_WORK","~/v2/foot/heelfe")); os.makedirs(W,exist_ok=True); J=os.environ.get("FARM_CPUS","2")
P={p["id"]:p for p in json.load(open(H+"../../v2/out/foot.json"))["parts"]}
HR=float(os.environ.get("HEEL_H",29.9)); ZU=float(os.environ.get("HEEL_UP",0)); HOLE=float(os.environ.get("HEEL_HOLE",0)); RP,RB,ZB_=14.,HOLE or 5.5,6.5;      # HOLE: radius of a free bore through the rubber, in which two steel pins stand as a stop
G=float(os.environ.get("HEEL_G",3.2)); BULK=300.*G; XH=-28.; XL=float(os.environ.get("HEEL_X",-60.)); XF=113.; EB=70e3; TB,WB=4.75,50.   # rubber's height; plate, boss radius, boss height; blade: stiffness along the foot (assumed for its layers), thickness, width
RE,RM,PW=eval("("+os.environ.get("HEEL_SHAPE","16,12,8")+")")      # a spool: radius at the steel, at the waist, how sharply it flares; 0: the barrel first drawn, with its groove
prof=(lambda z:RM+(RE-RM)*abs(2*np.asarray(z)/HR-1)**PW) if RE else (lambda z:13.6+1.6*np.sin(pi*z/HR)-1.5*np.exp(-((z/HR-.5)/.075)**2)); RE=RE or 13.6
def disc(n,nr):
    """half disc: core square, ring to the boss, rings to the edge; returns unit points (r-class, x, y) and quads"""
    a=.5*RB; g=np.linspace(-1,1,n+1); pts=[];idx={}
    for j in range(n//2+1):
        for i in range(n+1): idx["c",i,j]=len(pts); pts.append((a*g[i],a*2*j/n,0.))
    Q=[(idx["c",i,j],idx["c",i+1,j],idx["c",i+1,j+1],idx["c",i,j+1]) for j in range(n//2) for i in range(n)]
    per=[("c",n,j) for j in range(n//2+1)]+[("c",i,n//2) for i in range(n-1,-1,-1)]+[("c",0,j) for j in range(n//2-1,-1,-1)]; m=len(per); th=np.linspace(0,pi,m); prev=[idx[k] for k in per]; m2=max(2,n//3); inner=np.array([pts[i][:2] for i in prev]); C=np.c_[np.cos(th),np.sin(th)]
    for k in range(1,m2+1):
        t=k/m2; row=[]
        for i in range(m): row.append(len(pts)); q=inner[i]*(1-t)+C[i]*RB*t; pts.append((q[0],q[1],0.))
        Q+=[(prev[i],row[i],row[i+1],prev[i+1]) for i in range(m-1)]; prev=row
    s=np.linspace(0,1,nr+1); s=1-(1-s)**1.5                                     # finer towards the free edge
    for k in range(1,nr+1):
        row=[]
        for i in range(m): row.append(len(pts)); pts.append((C[i,0],C[i,1],s[k]))
        Q+=[(prev[i],row[i],row[i+1],prev[i+1]) for i in range(m-1)]; prev=row
    return np.array(pts),np.array(Q),prev
def levels(h):
    z=[0.]; 
    while z[-1]<HR/2-1e-9:
        d=min(h,.35*h+.35*z[-1]); d=min(d,h*.45+.12*abs(HR/2-z[-1])); z.append(z[-1]+d)
    z=np.array(z); z*=HR/2/z[-1]; k=np.argmin(abs(z-ZB_)); z[k]=ZB_; up=z.copy()
    if ZU: i=np.argmin(abs(up-ZU)); up[i]=ZU
    return np.r_[z,(HR-up[::-1])[1:]]
def build(h,blade):
    n=2*max(2,round(4/h)); p,Q,edge=disc(n,max(4,round(7/h))); Z=np.r_[-2.5,-1.25,levels(h),HR+1.25,HR+2.5]; X=[]
    for z in Z:
        R=float(prof(min(max(z,0),HR))) if 0<=z<=HR else RE
        q=p.copy(); o=p[:,2]>0; r=RB+(R-RB)*p[:,2]; q[o,0]=p[o,0]*r[o]; q[o,1]=p[o,1]*r[o]; q[:,2]=z; X.append(q)
    N=len(p); X=np.concatenate(X); E=np.concatenate([np.c_[Q+k*N,Q+(k+1)*N] for k in range(len(Z)-1)]); zc=np.repeat((Z[1:]+Z[:-1])/2,len(Q)); inner=np.tile((p[Q][:,:,2]==0).all(1)&(np.hypot(*p[Q][:,:,:2].mean(1).T)<RB),len(Z)-1)
    steel=(zc<0)|(zc>HR)|(((zc<ZB_)|(zc>HR-ZU))&inner); X[:,0]+=XH; mat=np.where(steel,1,0); keep=~(inner&(zc>0)&(zc<HR)) if HOLE else np.ones(len(E),bool); E,mat,=E[keep],mat[keep]; top=np.arange(len(Z)*N)[-N:]; edgef=[(k,i) for k in range(len(Z)-1) for i in range(len(edge)-1)]; outer=dict(edge=np.array(edge),N=N,Z=Z)
    bl=None
    if blade:
        x=np.unique(np.r_[np.arange(-68,XH-14,2.5),np.linspace(XH-14,XH+14,13),np.linspace(XH+14,XF,46)]); y=np.linspace(0,WB/2,9); z=-2.5-np.linspace(0,TB,4)[::-1]; g=np.stack(np.meshgrid(z,y,x,indexing="ij"),-1)[...,::-1].reshape(-1,3); nx,ny=len(x),len(y); i=np.array([[k*nx*ny+j*nx+a for a in(0,)] for k in range(1) for j in range(1)]); I=[(k*nx*ny+j*nx+a) for k in range(3) for j in range(ny-1) for a in range(nx-1)]; I=np.array(I); e=np.c_[I,I+1,I+1+nx,I+nx]; e=np.c_[e,e+nx*ny]+len(X); bl=dict(first=len(X),E0=len(E)); X=np.r_[X,g]; E=np.r_[E,e]; mat=np.r_[mat,np.full(len(e),2)]
    return X,E,mat,top,outer,bl
LAW=dict(NEO=lambda:f"*HYPERELASTIC,NEO HOOKE\n{G/2},{2/BULK}",YEOH=lambda:f"*HYPERELASTIC,YEOH\n{G/2},{-.055*G/2},{.0045*G/2},{2/BULK},1.,1.")
FACE={1:(0,1,2,3),2:(4,7,6,5),3:(0,4,5,1),4:(1,5,6,2),5:(2,6,7,3),6:(3,7,4,0)}
def run(tag,h,law,case,contact=True):
    """case: ('straight',travel) or ('foot',force,degrees)"""
    foot=case[0]=="foot"; X,E,mat,top,out,bl=build(h,foot); t0=time.time(); f=f"{W}/{tag}"; ne=len(E)
    fl=np.concatenate([np.sort(E[:,FACE[s]],1) for s in FACE]); fe=np.tile(np.arange(ne),6); fs=np.repeat(list(FACE),ne); _,ix,ct=np.unique(fl,axis=0,return_index=True,return_counts=True); k=ix[ct==1]; fe,fs=fe[k],fs[k]; c=np.array([X[E[e][list(FACE[s])]].mean(0) for e,s in zip(fe,fs)]); flat=c[:,1]<1e-6; r=np.hypot(c[:,0]-XH,c[:,1])
    rub=(mat[fe]==0)&~flat; st=(mat[fe]==1)&~flat; S=dict(GLO=rub&(c[:,2]<HR/2)&(c[:,2]>HR/2-4.5),GUP=rub&(c[:,2]>HR/2)&(c[:,2]<HR/2+4.5),BLO=rub&(c[:,2]<9),BUP=rub&(c[:,2]>HR-9),PLO=st&(c[:,2]<0)&(c[:,2]>-2.4),PUP=st&(c[:,2]>HR)&(c[:,2]<HR+2.4),TPL=st&(c[:,2]<-2.4))
    if foot: S["TBL"]=(mat[fe]==2)&(abs(c[:,2]+2.5)<1e-6)&(abs(c[:,0]-XH)<20); S["LOAD"]=(mat[fe]==2)&(abs(c[:,2]+2.5+TB)<1e-6)&(abs(c[:,0]-XL)<5)
    with open(f+".inp","w") as o:
        w=lambda q:o.write(q+"\n"); w("*NODE,NSET=NALL"); np.savetxt(o,np.c_[np.arange(1,len(X)+1),X],fmt="%d,%.8g,%.8g,%.8g")
        for m,(nm,ty) in enumerate((("RUB","C3D8"),("STE","C3D8"),("BLA","C3D8I"))):
            a=np.where(mat==m)[0]
            if len(a): w(f"*ELEMENT,TYPE={ty},ELSET={nm}"); np.savetxt(o,np.c_[a+1,E[a]+1],fmt="%d",delimiter=",")
        for k_,v in S.items(): w(f"*SURFACE,NAME={k_},TYPE=ELEMENT"); o.writelines(f"{e+1},S{s}\n" for e,s in zip(fe[v],fs[v]))
        w("*MATERIAL,NAME=MR\n"+LAW[law]()+"\n*SOLID SECTION,ELSET=RUB,MATERIAL=MR\n*MATERIAL,NAME=MS\n*ELASTIC\n206000.,.3\n*SOLID SECTION,ELSET=STE,MATERIAL=MS")
        if foot: w(f"*MATERIAL,NAME=MB\n*ELASTIC\n{EB},.3\n*SOLID SECTION,ELSET=BLA,MATERIAL=MB\n*TIE,NAME=T1,POSITION TOLERANCE=.5\nTPL,TBL")
        if contact:
            w("*SURFACE INTERACTION,NAME=SI\n*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n60.\n*FRICTION\n.4,20.")
            for a,b in(("GLO","GUP"),("BLO","PLO"),("BUP","PUP"))+((("BLO","TBL"),) if foot else ()): w(f"*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE\n{a},{b}")
        sym=np.where(X[:,1]<1e-7)[0]; w("*BOUNDARY"); [w(f"{i+1},2,2") for i in sym]; [w(f"{i+1},1,3") for i in top]
        if foot: [w(f"{i+1},1,3") for i in np.where(abs(X[:,0]-XF)<1e-6)[0] if i>=bl["first"]]
        else: low=np.where(abs(X[:,2]+2.5)<1e-6)[0]; [w(f"{i+1},1,2") for i in low]
        w(f"*STEP,NLGEOM,INC=400\n*STATIC\n.05,1.,1e-5,.05")
        if foot:
            F=np.array([sin(radians(case[2])),0,cos(radians(case[2]))])*case[1]/2; ff=np.zeros(len(X)); 
            for e,s in zip(fe[S["LOAD"]],fs[S["LOAD"]]): q=E[e][list(FACE[s])]; ff[q]+=np.linalg.norm(np.cross(X[q[2]]-X[q[0]],X[q[3]]-X[q[1]]))/8
            ff/=ff.sum(); w("*CLOAD"); [w(f"{i+1},{d+1},{ff[i]*F[d]:.8g}") for i in np.where(ff>0)[0] for d in(0,2) if F[d]]
        else: w("*BOUNDARY"); [w(f"{i+1},3,3,{case[1]}") for i in low]
        w("*NODE FILE,FREQUENCY=1\nU,RF\n*END STEP")
    r_=subprocess.run(["ccx",tag],cwd=W,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=J,CCX_NPROC_EQUATION_SOLVER=J)); return X,E,mat,top,frames(f+".frd",len(X)),dict(ended="Job finished" in r_.stdout,nodes=len(X),seconds=round(time.time()-t0))
def frames(f,n):
    T=[];U=None;t=None
    for l in open(f):
        if l.startswith("  100C"): t=float(l[12:24])
        elif l.startswith(" -4"): nm=l.split()[1]; U=[]
        elif l.startswith(" -1") and U is not None: U.append([int(l[3:13])]+[float(l[13+12*i:25+12*i]) for i in range(3)])
        elif l.startswith(" -3") and U: 
            q=np.zeros((n,3)); U=np.array(U); q[U[:,0].astype(int)-1]=U[:,1:]
            if nm=="DISP": T.append([t,q,None])
            elif T: T[-1][2]=q
            U=None
    return T
GP=np.array([[a,b,c] for c in(-1,1) for b in(-1,1) for a in(-1,1)])/sqrt(3); SG=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])
def strain(X,E,U):
    """largest pull and shear strain in each rubber brick, at its middle: stretches l1, l3; shear = l1 - l3 (equal to the angle in plain shear)"""
    dN=SG/8.; A=np.einsum("ni,enj->eij",dN,X[E]); B=np.einsum("ni,enj->eij",dN,(X+U)[E]); F=np.einsum("eij,ejk->eki",np.linalg.inv(A),B); s=np.linalg.svd(F,compute_uv=False); return s[:,0],s[:,2],s.prod(1),X[E].mean(1)
def look(X,E,mat,U):
    R=E[mat==0]; a,b,j,c=strain(X,R,U); g=a-b; i=int(np.argmax(g)); o=np.argsort(-g)[:max(1,len(g)//200)]; out=np.hypot(X[:,0]-XH,X[:,1]); v=(X+U)[np.unique(R)]; m=(v[:,2]>-2.5+U[mat_low(X)][:,2].mean()); return dict(shear=round(float(g[i]),3),at=np.round(c[i]-[XH,0,0],1).tolist(),shear_half_percent=round(float(g[o].min()),3),stretch=round(float(a.max()),3),squeeze=round(float(b.min()),3),volume=[round(float(j.min()),3),round(float(j.max()),3)],inner_r=round(float(np.hypot(v[:,0]-XH,v[:,1]).min()),2) if HOLE else None,bulge_r=round(float(np.hypot(v[:,0]-XH,v[:,1]).max()),2),x_from_to=[round(float(v[:,0].min()),1),round(float(v[:,0].max()),1)])
def mat_low(X): return np.where((abs(X[:,2]+2.5)<1e-6)&(np.hypot(X[:,0]-XH,X[:,1])<RE+.4))[0]
CASES={"970":(970,0),"1380":(1380,0),"4318":(4318,0),"970 slant":(970,-8),"4318 slant":(4318,-15)}      # N, degrees backwards: ordinary strike and slant from the walker's practice runs (first estimate), hard strike, heaviest once
def one(law,h,case):
    F_,deg=CASES[case]; X,E,mat,top,T,inf=run(f"f_{law}_{case.replace(' ','_')}_{h}",h,law,("foot",F_,deg))
    if not T: return dict(inf,failed=True)
    t,U,RF=T[-1]; L_=mat_low(X); u=U[L_].mean(0); q=X[L_]-X[L_].mean(0); tilt=degrees(np.polyfit(q[:,0],U[L_,2],1)[0]); b=np.where((abs(X[:,0]-XL)<1.6)&(X[:,2]<-3))[0]
    return dict(inf,share=round(t,3),spring_shortens=round(float(u[2]),2),lower_end_moves=np.round(u,2).tolist(),tilt_deg=round(tilt,2),heel_moves=np.round(U[b].mean(0),2).tolist(),post_carries_N=np.round(-2*RF[top].sum(0),0).tolist(),curve=[[round(F_*a),round(float(V[b,2].mean()),2),round(float(V[L_,2].mean()),2)] for a,V,_ in T],**look(X,E,mat,U))
def main():
    import multiprocessing as mp
    A=os.environ.get("MESHES","1.3,.9,.65").split(","); jobs=[(l,float(h),c) for l in os.environ.get("LAWS","NEO").split(",") for h in A for c in CASES if not(float(h)<.8 and "slant" in c)]; out=dict(what="force at x of the blade's end; curve: [force N, blade end up mm, spring shorter mm]",shape=[RE,RM,PW],free_height=HR,upper_boss=ZU,shear_modulus=G,load_at_x=XL,cases={})
    with mp.Pool(int(os.environ.get("POOL","4"))) as P:
        R=[(j,P.apply_async(one,j)) for j in jobs]
        for j,r in R: out["cases"][f"{j[0]} mesh {j[1]} {j[2]}"]=v=r.get(); print(j,{k:q for k,q in v.items() if k!="curve"},flush=True); json.dump(out,open(H+os.environ.get("OUT","heel_run.json"),"w"),indent=1)
if __name__=="__main__": main()
