"""Lays one cloth on each carbon part: the outer face is spread out flat with as little stretch as its shape allows (as rigid as possible, Sorkine and Alexa's method),
with one cut on the inner side where the part closes round the leg. cloth(V,F,name) gives back the map, lie(map,V,F) says for every corner of every triangle where it lies on the cloth, metres."""
import re,os,hashlib,numpy as np
PLATE=re.compile(r"^(valve_pad|pad)$"); STAR=re.compile(r"cowl|knee_cap")
def samples(V,F,n,rg):
    a,b,c=V[F[:,0]],V[F[:,1]],V[F[:,2]]; A=np.linalg.norm(np.cross(b-a,c-a),axis=1); k=rg.choice(len(F),n,p=A/A.sum()); u,v=rg.random((2,n)); q=u+v>1; u[q],v[q]=1-u[q],1-v[q]; return a[k]+u[:,None]*(b-a)[k]+v[:,None]*(c-a)[k]
def smooth(G,it,keep=None):
    for _ in range(it):
        P=np.pad(G,1,"edge"); M=(P[:-2,1:-1]+P[2:,1:-1]+P[1:-1,:-2]+P[1:-1,2:]+2*G)/6; G=np.where(keep,G,M) if keep is not None else M
    return G
def polar(P,ctr,star): d=P-ctr; t=np.arctan2(d[:,1],d[:,0]); r=np.hypot(d[:,0],d[:,1]); return (t,np.arctan2(d[:,2],r),np.linalg.norm(d,axis=1)) if star else (t,P[:,2],r)
def cloth(V,F,name,n=54,m=54):
    V=np.asarray(V,"f8"); F=np.asarray(F)
    if PLATE.match(name):                                      # a small plate: the cloth lies as cut from the roll
        c=V.mean(0); w,E=np.linalg.eigh(np.cov((V-c).T)); nrm=E[:,0]; up=np.array((0,0,1.)); up=up-nrm*(up@nrm)
        if np.linalg.norm(up)<.2: up=np.array((0,1.,0)); up=up-nrm*(up@nrm)
        up/=np.linalg.norm(up); ax=np.stack([np.cross(up,nrm),up],1); return dict(plate=1,c=c,ax=ax,stretch=(1.,1.))
    rg=np.random.default_rng(1); star=bool(STAR.search(name)); lo,hi=V.min(0),V.max(0); X=samples(V,F,300000,rg)
    ctr=np.array((-11.,0.,0.)) if not star else np.array((-6.,0.,lo[2]*.45+hi[2]*.55)) if "cowl" in name else np.array((lo[0]-14.,0.,(lo[2]+hi[2])/2))
    ab=lambda P:polar(P,ctr,star)
    t,b,r=ab(X); h,_=np.histogram(t,180,(-np.pi,np.pi)); g=np.r_[h,h]==0; best=(0,0); i=0                 # the widest gap round the axis is where the part is open
    while i<360:
        j=i
        while j<360 and g[j]: j+=1
        if j-i>best[0]: best=(j-i,(i+j)/2)
        i=max(j,i+1)
    closed=best[0]<3; cut=-np.pi/2 if closed else -np.pi+best[1]*np.pi/90; un=lambda t:(t-cut)%(2*np.pi); t=un(t)
    t0,t1=(0,2*np.pi) if closed else (t.min(),t.max()); b0,b1=np.percentile(b,.02),np.percentile(b,99.98)
    i=((t-t0)/(t1-t0)*(n-1)).round().astype(int).clip(0,n-1); j=((b-b0)/(b1-b0)*(m-1)).round().astype(int).clip(0,m-1); k=i*m+j; o=np.lexsort((r,k)); ks=k[o]; st=np.searchsorted(ks,np.arange(n*m)); en=np.searchsorted(ks,np.arange(n*m),"right"); R=np.full(n*m,np.nan)
    for c in np.flatnonzero(en>st): R[c]=r[o[st[c]+int((en[c]-st[c]-1)*.92)]]                    # the outer face, not ribs and bosses inside
    R=R.reshape(n,m); have=~np.isnan(R); G=np.where(have,R,0.); W=have.astype(float)
    for _ in range(400): G=np.where(have,R,smooth(G,1)); W=np.where(have,1.,smooth(W,1))
    G=np.where(have,R,G/np.maximum(W,1e-9)); G=smooth(G,3); T,B=np.meshgrid(np.linspace(t0,t1,n)+cut,np.linspace(b0,b1,m),indexing="ij")
    P=np.stack([G*np.cos(B)*np.cos(T),G*np.cos(B)*np.sin(T),G*np.sin(B)],-1) if star else np.stack([G*np.cos(T),G*np.sin(T),B],-1)
    I=np.arange(n*m).reshape(n,m); a,b_,c,d=I[:-1,:-1].ravel(),I[1:,:-1].ravel(),I[1:,1:].ravel(),I[:-1,1:].ravel(); Q=np.concatenate([np.stack([a,b_,c],1),np.stack([a,c,d],1),np.stack([a,b_,d],1),np.stack([b_,c,d],1)]); p=P.reshape(-1,3); hv=have.ravel()
    e1=p[Q[:,1]]-p[Q[:,0]]; e2=p[Q[:,2]]-p[Q[:,0]]; l=np.linalg.norm(e1,axis=1); x2=(e1*e2).sum(1)/l; y2=np.sqrt(np.maximum((e2**2).sum(1)-x2**2,1e-9)); L2=np.stack([np.zeros((len(Q),2)),np.stack([l,0*l],1),np.stack([x2,y2],1)],1)      # each triangle flat, true size
    wt=np.where(hv[Q].all(1),1.,.03); C=[]
    for s in range(3): u,v=L2[:,(s+1)%3]-L2[:,s],L2[:,(s+2)%3]-L2[:,s]; C.append(((u*v).sum(1)/np.maximum(abs(u[:,0]*v[:,1]-u[:,1]*v[:,0]),1e-9)).clip(.02,20)*wt/2)      # weight of the edge opposite corner s
    N=n*m; A=np.zeros((N,N))
    for s in range(3): i,j=Q[:,(s+1)%3],Q[:,(s+2)%3]; np.add.at(A,(i,i),C[s]); np.add.at(A,(j,j),C[s]); np.add.at(A,(i,j),-C[s]); np.add.at(A,(j,i),-C[s])
    A[0,0]+=1.; inv=np.linalg.inv(A)
    du=np.linalg.norm(np.diff(P,axis=0),axis=2).mean(1); dv=np.linalg.norm(np.diff(P,axis=1),axis=2).mean(0); U=np.stack(np.meshgrid(np.r_[0,np.cumsum(du)],np.r_[0,np.cumsum(dv)],indexing="ij"),-1).reshape(-1,2)
    for _ in range(80):
        S=np.zeros((len(Q),2,2))
        for s in range(3): i,j=(s+1)%3,(s+2)%3; S+=C[s][:,None,None]*np.einsum("ni,nj->nij",U[Q[:,j]]-U[Q[:,i]],L2[:,j]-L2[:,i])
        th=np.arctan2(S[:,1,0]-S[:,0,1],S[:,0,0]+S[:,1,1]); Rm=np.stack([np.stack([np.cos(th),-np.sin(th)],1),np.stack([np.sin(th),np.cos(th)],1)],1); rhs=np.zeros((N,2))
        for s in range(3): i,j=(s+1)%3,(s+2)%3; q=C[s][:,None]*np.einsum("nij,nj->ni",Rm,L2[:,j]-L2[:,i]); rhs+=np.stack([np.bincount(Q[:,j],q[:,k],N)-np.bincount(Q[:,i],q[:,k],N) for k in(0,1)],1)
        U=inv@rhs
    E=np.stack([U[Q[:,1]]-U[Q[:,0]],U[Q[:,2]]-U[Q[:,0]]],2)@np.linalg.inv(np.stack([L2[:,1],L2[:,2]],2)); sv=np.linalg.svd(E[hv[Q].all(1)],compute_uv=False)
    H=U.reshape(n,m,2); w=(H[:,1:]-H[:,:-1])[have[:,1:]&have[:,:-1]].sum(0); an=np.arctan2(w[0],w[1]); H=H@np.array([[np.cos(an),np.sin(an)],[-np.sin(an),np.cos(an)]])      # the warp runs up the leg on the whole
    H=H-H[n//2,m//2]
    return dict(plate=0,ctr=ctr,star=star,cut=cut,closed=closed,box=(t0,t1,b0,b1),H=H,stretch=tuple(np.percentile(sv,(2,98))))
def lie(M,V,F):
    V=np.asarray(V,"f8")
    if M["plate"]: return ((V-M["c"])@M["ax"])[F]*1e-3
    H=M["H"]; n,m=H.shape[:2]; t0,t1,b0,b1=M["box"]; tv,bv,_=polar(V,M["ctr"],M["star"]); tc=((tv-M["cut"])%(2*np.pi))[F]
    if M["closed"]: far=tc.max(1)-tc.min(1)>np.pi; tc=np.where(far[:,None]&(tc<np.pi),tc+2*np.pi,tc)
    x=(tc-t0)/(t1-t0)*(n-1); y=((bv[F]-b0)/(b1-b0)*(m-1)).clip(-.5,m-.5); i=np.floor(x).astype(int).clip(0,n-2); j=np.floor(y).astype(int).clip(0,m-2); fx,fy=(x-i)[...,None],(y-j)[...,None]
    return ((H[i,j]*(1-fx)+H[i+1,j]*fx)*(1-fy)+(H[i,j+1]*(1-fx)+H[i+1,j+1]*fx)*fy)*1e-3
def kept(V,F,name):                                            # the map of this very solid, from $CLOTH_MAPS (~/v2/cloth) if it was laid before
    d=os.path.expanduser(os.environ.get("CLOTH_MAPS","~/v2/cloth")); k=hashlib.sha1(np.round(np.asarray(V)*100).astype("i4").tobytes()+np.asarray(F).astype("i4").tobytes()+name.encode()).hexdigest()[:16]; q=f"{d}/{name}_{k}.npz"
    if os.path.exists(q): Z=np.load(q); return {a:Z[a] for a in Z.files}
    M=cloth(V,F,name); os.makedirs(d,exist_ok=True); np.savez(q+".tmp.npz",**M); os.replace(q+".tmp.npz",q); return M
if __name__=="__main__":                                       # python renders/layup.py: how much each cloth had to give
    import json; O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); J=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","v2","out")
    for mod in("socket","foot","covers"):
        z=np.load(f"{O}/{mod}.npz")
        for q in json.load(open(f"{J}/{mod}.json"))["parts"]:
            if q["mat"]=="carbon": t=np.array(q["T"][0]).reshape(3,4); v=z[q["id"]+":v"]@t[:,:3].T+t[:,3]; f=z[q["id"]+":f"].reshape(-1,3); i=kept(v,f,q["id"]); c=lie(i,v,f); print(q["id"],"stretch %.2f to %.2f"%tuple(i["stretch"]),"cut on the inner side" if i.get("closed") else "",np.isfinite(c).all())
