"""python making/contact.py DIR      one-sided contact without friction, linear metals: reads DIR/job.npz (making/arch_fe.py job), solves all cases and rounds side by side by conjugate gradients, writes DIR/s.npz: stress in each element, push on each contact face, pull in each stub. CASES=name,name picks cases by their beginning."""
import sys,time,numpy as np, scipy.sparse as sp
import os,subprocess
L=sys.argv[1]; Z=np.load(L+"/job.npz"); X,T,D,mat=Z["X"],Z["T"],Z["D"],Z["mat"]; N=len(X); t0=time.time()
say=lambda *a:print(f"[{time.time()-t0:6.0f}s]",*a,flush=True)
a,b=.1381966011250105,.5854101966249685; pts=[(a,a,a),(b,a,a),(a,b,a),(a,a,b)]
def dN(x,y,z): w=1-x-y-z; return np.array([[1-4*w]*3,[4*x-1,0,0],[0,4*y-1,0],[0,0,4*z-1],[4*(w-x),-4*x,-4*x],[4*y,4*x,0],[-4*y,4*(w-y),-4*y],[-4*z,-4*z,4*(w-z)],[4*z,0,4*x],[0,4*z,4*y]],float)
K=sp.csr_matrix((3*N,3*N))
for c0 in range(0,len(T),20000):
    t=T[c0:c0+20000]; Dm=D[mat[c0:c0+20000]]; k=np.zeros((len(t),30,30))
    for q in pts:
        d=dN(*q); J=np.einsum("eni,nj->eij",X[t],d); iJ=np.linalg.inv(J); G=np.einsum("nj,eji->eni",d,iJ); w=np.abs(np.linalg.det(J))/24
        B=np.zeros((len(t),6,30)); x,y,z=G[:,:,0],G[:,:,1],G[:,:,2]
        B[:,0,0::3]=x; B[:,1,1::3]=y; B[:,2,2::3]=z; B[:,3,0::3]=y; B[:,3,1::3]=x; B[:,4,0::3]=z; B[:,4,2::3]=x; B[:,5,1::3]=z; B[:,5,2::3]=y
        k+=np.einsum("eai,eab,ebj,e->eij",B,Dm,B,w,optimize=True)
    g=(3*t[:,:,None]+np.arange(3)).reshape(len(t),30); K=K+sp.csr_matrix((k.ravel(),(np.repeat(g,30,1).ravel(),np.tile(g,(1,30)).ravel())),shape=(3*N,3*N))
C=lambda n,s:sp.csr_matrix((Z[n+"_v"],(Z[n+"_i"],Z[n+"_j"])),shape=(s,3*N))
S=C("tie",int(Z["tie_n"])); K=K+S.T@sp.diags(Z["tie_k"])@S; B=C("con",int(Z["con_n"])); g0=Z["g0"]                     # g0 [steps, rows]
held=Z["held"]; NAMES=Z["names"]; CS=[i for i,q in enumerate(NAMES) if not os.environ.get("CASES") or any(str(q).startswith(o) for o in os.environ["CASES"].split(","))]; UE=Z["UE"][CS]; Fo=Z["F"][CS]; NAMES=NAMES[CS]; nc=len(Fo); free=np.ones(3*N,bool); hd=(3*held[:,None]+np.arange(3)).ravel(); free[hd]=False; fr=np.nonzero(free)[0]
Kff=K[fr][:,fr].tocsr(); Kfh=K[fr][:,hd]; Bf=B[:,fr].tocsr(); Bh=B[:,hd]; Kff.sort_indices(); say("dofs",len(fr),"contact rows",B.shape[0],"cases",nc)

import numba as nb
nb.set_num_threads(int(os.environ.get("OMP_NUM_THREADS","4")))
@nb.njit(parallel=True,fastmath=True)
def mv(p,j,v,x,y):
    m=x.shape[1]
    for r in nb.prange(len(p)-1):
        t=np.zeros(m)
        for q in range(p[r],p[r+1]):
            a=v[q]; c=j[q]
            for k in range(m): t[k]+=a*x[c,k]
        y[r]=t
@nb.njit(parallel=True,fastmath=True)
def upd(x,r,p,Ap,al,Bi,z,T):                          # x+=al p; r-=al Ap; z=Bi r;  T: sums a thread -> r.r
    m=x.shape[1]; nt=T.shape[0]; n=x.shape[0]//3; T[:]=0
    for t in nb.prange(nt):
        for a in range(t*n//nt,(t+1)*n//nt):
            for d in range(3):
                e=3*a+d
                for k in range(m): x[e,k]+=al[k]*p[e,k]; r[e,k]-=al[k]*Ap[e,k]; T[t,k]+=r[e,k]*r[e,k]
            for d in range(3):
                for k in range(m): z[3*a+d,k]=Bi[a,d,0]*r[3*a,k]+Bi[a,d,1]*r[3*a+1,k]+Bi[a,d,2]*r[3*a+2,k]
@nb.njit(parallel=True,fastmath=True)
def dot(a,b,T):
    m=a.shape[1]; nt=T.shape[0]; n=len(a); T[:]=0
    for t in nb.prange(nt):
        for e in range(t*n//nt,(t+1)*n//nt):
            for k in range(m): T[t,k]+=a[e,k]*b[e,k]
@nb.njit(parallel=True,fastmath=True)
def xpby(p,z,be):
    for e in nb.prange(len(p)):
        for k in range(p.shape[1]): p[e,k]=z[e,k]+be[k]*p[e,k]
ns=len(g0); M=ns*nc; n=len(fr); kc=1/Z["soft"]; BfT=Bf.T.tocsr()
q0=np.stack([g0[s]+Bh@UE[c].ravel() for s in range(ns) for c in range(nc)],1); R0=np.stack([Fo[c].ravel()[fr]-Kfh@UE[c].ravel() for s in range(ns) for c in range(nc)],1)
dg=Kff.diagonal()+0.3*(BfT.multiply(BfT)@kc); 
# three by three blocks as the helper matrix
nn=n//3; ro=np.repeat(np.arange(n),np.diff(Kff.indptr)); k3=(ro//3==Kff.indices//3); Bl=np.zeros((nn,3,3)); Bl[ro[k3]//3,ro[k3]%3,Kff.indices[k3]%3]=Kff.data[k3]; b2=(BfT.multiply(BfT)@kc).reshape(nn,3); Bl[:,range(3),range(3)]+=.5*b2; Bi=np.linalg.inv(Bl)
# coarse helper: each lump of 7 mm moves as a rigid piece
Xf=X[fr[::3]//3]; body=(fr[::3]//3>=int(Z["nA"])).astype(int); cell=np.floor(Xf/float(os.environ.get("LUMP","7"))).astype(int); _,ag=np.unique(np.c_[body,cell],axis=0,return_inverse=True); ag=ag.ravel(); cn=np.array([np.bincount(ag,Xf[:,d]) for d in range(3)]).T/np.bincount(ag)[:,None]; dx=(Xf-cn[ag])/4
ii=[];jj=[];vv=[]; no=np.arange(nn)
for d in range(3): ii.append(3*no+d); jj.append(6*ag+d); vv.append(np.ones(nn))
for d,(u,v) in enumerate(((1,2),(2,0),(0,1))): ii+=[3*no+v,3*no+u]; jj+=[6*ag+3+d]*2; vv+=[dx[:,u],-dx[:,v]]
Pc=sp.csr_matrix((np.concatenate(vv),(np.concatenate(ii),np.concatenate(jj))),shape=(n,6*(ag.max()+1))); Bp=Bf@Pc; Ac=(Pc.T@(Kff@Pc)+.5*Bp.T@sp.diags(kc)@Bp).toarray(); Ac+=np.eye(len(Ac))*1e-9*Ac.trace()/len(Ac); Aci=np.linalg.inv(Ac); PT=Pc.T.tocsr(); say("coarse",len(Ac))
TT=np.zeros((nb.get_num_threads(),M))
def coarse(r): return Pc@(Aci@(PT@r))
def dt(a,b): dot(a,b,TT); return TT.sum(0)
def A(x,on): y=np.empty_like(x); mv(Kff.indptr,Kff.indices,Kff.data,x,y); return y+BfT@((Bf@x)*on*kc[:,None])
# start: each side of the leg follows the edges' own movement (a straight-line fit), the arch the fit of both; what is left to solve is small
Xh=X[hd[::3]//3]; Q=lambda P:np.c_[np.ones(len(P)),P/50.]; sd=np.sign(Xh[:,1]); x=np.zeros((n,M)); isA=fr[::3]//3<int(Z["nA"]); Xq=X[fr[::3]//3]
for m in range(M):
    ue=UE[m%nc].reshape(-1,3); fit=lambda k:np.linalg.lstsq(Q(Xh[k]),ue[k],rcond=1e-6)[0]; u0=np.where((Xq[:,1]>0)[:,None],Q(Xq)@fit(sd>0),Q(Xq)@fit(sd<0)); u0[isA]=(Q(Xq)@fit(sd!=0))[isA]; x[:,m]=u0.ravel()
load=np.array([np.linalg.norm(Fo[m%nc]) for m in range(M)]); load=np.where(load>0,load,load.max());      # a case that only moves the edges has no load of its own (stumble): measured by the largest. Not run since this was mended
AR=np.arange(n)[np.repeat(isA,3)]
on=(q0+Bf@x)<=0
for it in range(60):
    b=R0-BfT@(q0*on*kc[:,None]); nb_=load; r=b-A(x,on); z=np.empty_like(r); o=np.zeros(M); upd(x,r,r,r,o,Bi,z,TT); z+=coarse(r); p=z.copy(); rz=dt(r,z); tol=1e-2 if it<6 else 2e-4
    for cg in range(6000):
        Ap=A(p,on); al=rz/np.maximum(dt(p,Ap),1e-300); upd(x,r,p,Ap,al,Bi,z,TT); e=np.sqrt(TT.sum(0))/nb_
        if cg%50==0: say("   ",cg,f"{e.max():.1e}")
        if not np.isfinite(e).all() or (cg==0 and it==0 and not np.isfinite(rz).all()): sys.exit("not a number: ended")
        if cg>=1500 and e.max()>1: sys.exit("the rest does not fall: ended")
        if e.max()<tol: break
        z+=coarse(r); rn=dt(r,z); xpby(p,z,rn/np.maximum(rz,1e-300)); rz=rn
    gap=q0+Bf@x; new=gap<0; d=(new!=on).sum(0); say("round",it,"cg",cg,"rest",f"{e.max():.1e}","changed",d.tolist())
    if d.max()==0 and tol<1e-3: break
    on=new
r=R0-BfT@(q0*on*kc[:,None])-A(x,on); say('unbalanced on the arch, N, x y z:',[[round(float(r[AR[d::3],m].sum()),1) for d in range(3)] for m in range(M)])
lam=-gap*on*kc[:,None]; U=np.zeros((ns,nc,N,3),"f4"); LAM=np.zeros((ns,nc,len(q0)))
for m in range(M):
    s,c=divmod(m,nc); u=np.zeros(3*N); u[fr]=x[:,m]; u[hd]=UE[c].ravel(); U[s,c]=u.reshape(-1,3); LAM[s,c]=lam[:,m]; say("step",s,"case",c,"pressing",int((lam[:,m]>0).sum()),"of",len(lam),"sum",round(lam[:,m].sum()),"N")
# only answers go home: von Mises stress and mean stress of each element, contact forces, forces in the screw ties
VM=np.zeros((ns,nc,len(T)),"f4"); PM=np.zeros((ns,nc,len(T)),"f4")
for c0 in range(0,len(T),20000):
    t=T[c0:c0+20000]; Dm=D[mat[c0:c0+20000]]
    for q in pts:
        d=dN(*q); J=np.einsum("eni,nj->eij",X[t],d); G=np.einsum("nj,eji->eni",d,np.linalg.inv(J))
        for s in range(ns):
            for c in range(nc):
                H=np.einsum("eni,enj->eij",U[s,c][t].astype(float),G); e=np.stack([H[:,0,0],H[:,1,1],H[:,2,2],H[:,0,1]+H[:,1,0],H[:,0,2]+H[:,2,0],H[:,1,2]+H[:,2,1]],1); S_=np.einsum("eab,eb->ea",Dm,e); m=S_[:,:3].mean(1); v=np.sqrt(1.5*((S_[:,:3]-m[:,None])**2).sum(1)+3*(S_[:,3:]**2).sum(1))
                VM[s,c,c0:c0+20000]=np.maximum(VM[s,c,c0:c0+20000],v); PM[s,c,c0:c0+20000]+=m/4
TF=np.array([[Z["tie_k"]*(S@U[s,c].astype(float).ravel()) for c in range(nc)] for s in range(ns)],"f4")
GAP=np.array([[gap[:,s*nc+c] for c in range(nc)] for s in range(ns)],"f4")
np.savez_compressed(L+"/s.npz",vm=VM,pm=PM,lam=LAM.astype("f4"),tie=TF,gap=GAP,names=NAMES)
