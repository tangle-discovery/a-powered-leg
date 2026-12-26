"""Heat rays between the surfaces, by throwing them.   python rays.py <geometry folder> [rays a surface]     writes <folder>/rays.json: F[i][j], the share of what leaves i that lands on j
From points spread evenly over each surface's skin, in cosine directions, a ray walks through the same 1 mm grid of solids the air's walls were drawn from, until it hits one or leaves (then it lands on "room").
Air does not hold up these rays. W_ray(i) then follows for grey surfaces of one temperature each; see watts()."""
import sys,os,json,numpy as np
from numba import njit
SIG=5.670e-8; EPS=dict(default=.85)      # black anodising, painted carbon, rubber, plastic: assumed 0.85 for all. result.json says what 0.7 would change
@njit(cache=True)
def throw(P,D,solid,n,h):
    out=np.full(len(P),-1,np.int64)
    for r in range(len(P)):
        x,y,z=P[r]; a,b,c=D[r]; t=0.; ix,iy,iz=int(np.floor(x)),int(np.floor(y)),int(np.floor(z)); sx=1 if a>0 else -1; sy=1 if b>0 else -1; sz=1 if c>0 else -1
        tx=((ix+(a>0))-x)/a if a!=0 else 1e30; ty=((iy+(b>0))-y)/b if b!=0 else 1e30; tz=((iz+(c>0))-z)/c if c!=0 else 1e30; da=abs(1/a) if a!=0 else 1e30; db=abs(1/b) if b!=0 else 1e30; dc=abs(1/c) if c!=0 else 1e30
        while True:
            if tx<ty and tx<tz: ix+=sx; tx+=da
            elif ty<tz: iy+=sy; ty+=db
            else: iz+=sz; tz+=dc
            if ix<0 or iy<0 or iz<0 or ix>=n[0] or iy>=n[1] or iz>=n[2]: break
            if solid[ix,iy,iz]: out[r]=(ix*n[1]+iy)*n[2]+iz; break
    return out
def read(folder):
    V=[];F={};k=None
    for l in open(folder+"/leg.obj"):
        if l[0]=="v": V.append(l[2:].split())
        elif l[0]=="g": k=l[2:].strip(); F[k]=[]
        else: F[k].append(l[2:].split())
    return np.array(V,float)*1000,{k:np.array(f,int)-1 for k,f in F.items()}
def main(folder,N=60000):
    sys.path.insert(0,folder+"/tree/v2"); sys.dont_write_bytecode=True; from scipy.spatial import cKDTree
    V,F=read(folder); Z=np.load(folder+"/labels.npz"); S=Z["solid"]; lo=Z["lo"]; rng=np.random.default_rng(7); names=list(F); n=np.array(S.shape); C=np.concatenate([V[f].mean(1) for f in F.values()]); own=np.repeat(np.arange(len(names)),[len(f) for f in F.values()]); tree=cKDTree(C); O={}; A={}
    for i,k in enumerate(names):
        f=F[k]; a,b,c=V[f[:,0]],V[f[:,1]],V[f[:,2]]; g=np.cross(b-a,c-a); ar=np.linalg.norm(g,axis=1)/2; A[k]=float(ar.sum()/100); j=rng.choice(len(f),N,p=ar/ar.sum()); u=rng.random((N,2)); q=u.sum(1)>1; u[q]=1-u[q]; P=a[j]+(b-a)[j]*u[:,:1]+(c-a)[j]*u[:,1:]; nn=g[j]/(2*ar[j,None])
        # the skin's normals must look into the air: test one step along them
        side=lambda s:S[tuple(np.clip(np.floor(P+s*1.6*nn-lo).astype(int),0,n-1).T)]; 
        if side(1).mean()>side(-1).mean(): nn=-nn
        d=rng.normal(size=(N,3)); d/=np.linalg.norm(d,axis=1)[:,None]; d=nn+d*.99999; d/=np.linalg.norm(d,axis=1)[:,None]
        P=P+nn*1.0; q=S[tuple(np.clip(np.floor(P-lo).astype(int),0,n-1).T)]; hit=throw((P-lo)[~q],d[~q],S,n,1.); got=hit>=0; w=np.zeros(len(names)+1); w[-1]=(~got).sum()
        h=hit[got]; X=np.stack([h//(n[1]*n[2]),h//n[2]%n[1],h%n[2]],1)+.5+lo; _,t=tree.query(X,workers=2); w[:-1]+=np.bincount(own[t],minlength=len(names)); O[k]=(w/w.sum()).tolist()
    # make the exchange mutual: A F the same both ways, rows sum to one, own share kept
    a=np.array([A[k] for k in names]); M=np.array([O[k] for k in names]); G=a[:,None]*M[:,:-1]; asym=float(np.abs(G-G.T).sum()/G.sum()); G=(G+G.T)/2; room=a*M[:,-1]
    for _ in range(200): s=a/(G.sum(1)+room); G*=np.sqrt(s[:,None]*s[None]); room*=s
    json.dump(dict(names=names,area_cm2=A,F=(G/a[:,None]).round(6).tolist(),room=(room/a).round(6).tolist(),rays=N,one_way_minus_other_way=asym),open(folder+"/rays.json","w")); print("mismatch before balancing",round(asym,4)); [print(k,"sees the room",round(float(r),3)) for k,r in zip(names,room/a)]
def watts(folder,T,Tr,eps=None):
    """W each surface sends out by rays, grey surfaces; T: C by surface, Tr: room C"""
    R=json.load(open(folder+"/rays.json")); n=R["names"]; F=np.array(R["F"]); r=np.array(R["room"]); a=np.array([R["area_cm2"][k] for k in n])*1e-4; e=np.array([(eps or EPS).get(k,(eps or EPS)["default"]) for k in n]); t=lambda c:SIG*(c+273.15)**4
    E=np.array([t(T.get(k,Tr)) for k in n]); J=np.linalg.solve(np.eye(len(n))-(1-e)[:,None]*F,e*E+(1-e)*r*t(Tr)); return dict(zip(n,(a*(J-F@J-r*t(Tr))).tolist()))
if __name__=="__main__": main(os.path.abspath(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 60000)
