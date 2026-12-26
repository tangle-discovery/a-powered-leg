"""python dwall.py <+1|-1> : one half of the fixed duct, 0.5 mm grid"""
import numpy as np,sys; from scipy import ndimage as nd; from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import maximum_flow,breadth_first_order as bfs
sd=int(sys.argv[1]); z=np.load("own.npz"); F,S,lo,h=z["F"],z["S"],z["lo"],.5; X,Y,Z=[lo[a]+(np.arange(F.shape[a])+.5)*h for a in range(3)]
a,b,e=(X>-62)&(X<48),(sd*Y>-3)&(sd*Y<56),(Z>244)&(Z<436); c=np.ix_(a,b,e); F,S=F[c],S[c]; X,Y,Z=X[a],Y[b],Z[e]; yy=sd*Y; d=(nd.distance_transform_edt(~S)*h).astype(np.float32); f=F==0; x3,y3,z3=X[:,None,None],yy[None,:,None],Z[None,None,:]
r_=np.load("../ductN/rooms.npz"); rs=tuple(r_["shape"]); ins=np.unpackbits(r_["ins"],count=int(np.prod(rs))).reshape(rs).astype(bool)[np.ix_(*[np.clip(((v-r_["lo"][q])/.5).astype(int),0,rs[q]-1) for q,v in enumerate((X,Y,Z))])]
fr=(F==2)&(y3>25); lim=np.where(fr.any(1),yy[(fr*np.arange(len(yy))[None,:,None]).argmax(1)],np.nan); i_=nd.distance_transform_edt(np.isnan(lim),return_distances=False,return_indices=True); lim=lim[tuple(i_)]; f&=ins&((y3<lim[:,None,:])|(x3>20)); del ins,fr
def duct(xf,zt,y0,xr=-52):
    D=f&(d>1.5)&(z3>251)&(z3<424)&(((z3<zt)&(x3>xf))|((z3>=zt)&(x3>xr)&((y3>y0)|(x3>3)))); hs=(np.abs(X+27)<21)[:,None]&(np.abs(Z-394.5)<21)[None]
    for j in np.where(yy>23.6)[0]: D[:,j]&=~hs
    L,n=nd.label(D); k=np.bincount(L[(X>8)&(X<36)][:,(yy>0)&(yy<30)][:,:,(Z>276)&(Z<279)].ravel(),minlength=n+1); k[0]=0; return L==k.argmax()
def cut(D):
    n=[k//2 for k in D.shape]; g=D[:2*n[0],:2*n[1],:2*n[2]].reshape(n[0],2,n[1],2,n[2],2).sum((1,3,5))>=4; x,y,q=[v[:2*k].reshape(-1,2).mean(1) for v,k in zip((X,yy,Z),n)]; r=np.hypot((x+27)[:,None],(q-394.5)[None]); N=int(g.sum()); I=-np.ones(g.shape,np.int32); I[g]=np.arange(N); s=I[g&((q>276)&(q<279))[None,None]&(x>5)[:,None,None]]; t=np.concatenate([I[:,j][g[:,j]&(r<19)&(r>10.2)] for j in np.where((y>21.6)&(y<23.6))[0]]); A,B=[],[]
    if not len(t): return "no way to the fan"
    for a in range(3): p=I[tuple(slice(0,-1) if b==a else slice(None) for b in range(3))].ravel(); w=I[tuple(slice(1,None) if b==a else slice(None) for b in range(3))].ravel(); m=(p>=0)&(w>=0); A+=[p[m],w[m]]; B+=[w[m],p[m]]
    c=np.concatenate([np.ones(sum(map(len,A)),np.int32),np.full(len(s)+len(t),9,np.int32)]); A=np.concatenate(A+[np.full(len(s),N),t]); B=np.concatenate(B+[s,np.full(len(t),N+1)]); M=coo_matrix((c,(A,B)),shape=(N+2,N+2)).tocsr(); R=maximum_flow(M,N,N+1,method="dinic"); e=(M-R.flow).tocsr(); e.data=(e.data>0).astype(np.int8); e.eliminate_zeros(); on=np.zeros(N+2,bool); on[bfs(e,N,return_predecessors=False)]=True; m=on[A]&~on[B]&(A<N)&(B<N); G_=np.argwhere(g); P,Q=G_[A[m]],G_[B[m]]; flat=(Q-P).sum(0)
    return "least %.2f cm2 by cell faces, %.2f flat; x %s y %s z %s"%(R.flow_value/100,np.linalg.norm(flat)/100,*[(round(float(v[P[:,k]].min())),round(float(v[P[:,k]].max()))) for k,v in enumerate((x,y,q))])
Y0=19.4
for xf,zt in((-16,328),): print("side",sd,"front line x",xf,"up to z",zt,cut(duct(xf,zt,Y0)&(z3>276)),flush=True)
D=duct(-16,328,Y0); hs=(np.abs(X+27)<21)[:,None,None]&((Z>373)&(Z<424))[None,None]; W=nd.binary_dilation(D,iterations=2)&~D&f&(x3<24.5); L,n=nd.label(W); k=np.bincount(L.ravel()); k[0]=0; W&=k[L]>100
rest=f&~D&(z3>250.6)&(z3<423.6)&(x3<12)&~(hs&(y3>23.4)); lip=f&(z3>249)&(z3<251.2)&(x3>10)&(x3<24.5)&(y3<40); np.savez_compressed(f"half{sd}.npz",W=W,D=D,rest=rest,lip=lip,X=X,Y=Y,Z=Z); print("wall cm2 %.0f, cm3 %.1f; duct air cm3 %.0f; slot shut by the lip cm2 %.2f"%(W.sum()*h**3/100,W.sum()*h**3/1e3,D.sum()*h**3/1e3,lip[:,:,int((250-Z[0])/h)].sum()*h*h/100))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; g,ax=plt.subplots(2,6,figsize=(26,17))
for a,q in zip(ax.ravel(),(250,256,266,278,284,300,308,326,350,372,394,416)): k=int((q-Z[0])/h); a.imshow(np.where(W[:,:,k],3,np.where(D[:,:,k],9,np.where(lip[:,:,k],6,np.where(rest[:,:,k],0,np.where(F[:,:,k]>0,7,np.where(S[:,:,k],1,8)))))),origin="lower",extent=(Y[0],Y[-1],X[0],X[-1]),cmap="tab10",vmin=0,vmax=9,interpolation="nearest"); a.set_title(f"z {q}"); a.grid(alpha=.3)
plt.tight_layout(); plt.savefig("half%d.png"%sd,dpi=52)
