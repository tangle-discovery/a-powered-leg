"""How the loom finds its way: a wire is a chain of points with a length, a stiffness and a thickness, pushed out of everything solid.
    F=Field(skip={"loom"})                     all pieces of the neighbours, filled into a grid of 0.8 mm, one grid for each group that moves
    p=route(F,A,dA,B,dB,via,r,R)               from A (leaving along dA) to B (leaving along dB), past the points `via`; r half thickness, R the tightest bend allowed
    q=settle(F,p0,length,ends,pose,r,R)        the same wire with its length kept, when the ends have moved with the knee or the ankle
The grid only guides: distances are to the surface, half a cell nearer than the first filled cell, and good to about half a cell. What counts afterwards is v2/pairs.py on the finished solids. Units mm. Kinematics from layout.py: knee bends 0 to 120, ankle -20 (toes down) to +20 (toes up)."""
import sys,os,json,hashlib
_h=os.path.dirname(os.path.abspath(__file__)); sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=_h]      # v2/socket.py must not stand in for Python's own
import numpy as np, numba as nb
from scipy import ndimage, optimize
sys.path.append(_h); import layout as L
O=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); H=float(os.environ.get("LOOM_H",.8)); LO=np.array([-72.,-54.,92.]); HI=np.array([48.,54.,566.]); N=np.ceil((HI-LO)/H).astype(int)
@nb.njit(cache=True)
def _fill(D,T,lo,h):
    """adds +1/-1 where the upward line of each column crosses a triangle: the running sum along z is then more than 0 inside a closed solid"""
    nx,ny,nz=D.shape
    for t in range(len(T)):
        ax,ay,az=T[t,0]; bx,by,bz=T[t,1]; cx,cy,cz=T[t,2]; a=(bx-ax)*(cy-ay)-(by-ay)*(cx-ax)
        if abs(a)<1e-9: continue
        i0=max(0,int(np.ceil((min(ax,bx,cx)-lo[0])/h))); i1=min(nx-1,int(np.floor((max(ax,bx,cx)-lo[0])/h))); j0=max(0,int(np.ceil((min(ay,by,cy)-lo[1])/h))); j1=min(ny-1,int(np.floor((max(ay,by,cy)-lo[1])/h)))
        for i in range(i0,i1+1):
            x=lo[0]+i*h
            for j in range(j0,j1+1):
                y=lo[1]+j*h; u=((x-ax)*(cy-ay)-(y-ay)*(cx-ax))/a; v=((bx-ax)*(y-ay)-(by-ay)*(x-ax))/a
                if u<0 or v<0 or u+v>1: continue
                k=int(np.ceil((az+u*(bz-az)+v*(cz-az)-lo[2])/h)); k=max(k,0)
                if k<nz: D[i,j,k]+=-1 if a>0 else 1
class Field:
    def __init__(s,skip=("loom",),drop=lambda m,i:False,extra=(),regroup=lambda m,p:p["group"]):
        s.g={}; tri={}; off=np.array([.0137,.0211,.0173]); CD=os.path.expanduser(os.environ.get("LOOM_FIELD","~/v2/loom/field")); os.makedirs(CD,exist_ok=True)
        for M in sorted(f[:-5] for f in os.listdir(_h+"/out") if f.endswith(".json")):
            if M in skip: continue
            Z=np.load(f"{O}/{M}.npz")
            for p in json.load(open(f"{_h}/out/{M}.json"))["parts"]:
                if drop(M,p["id"]) or p["id"]+":v" not in Z: continue
                V,F=Z[p["id"]+":v"],Z[p["id"]+":f"]
                for t in np.array(p["T"]).reshape(-1,3,4):
                    W=(V@t[:,:3].T+t[:,3]+off).astype("f4")
                    if (W.max(0)<LO).any() or (W.min(0)>HI).any(): continue
                    tri.setdefault(regroup(M,p),[]).append(W[F])
        for g,T in extra: tri.setdefault(g,[]).append((T+off).astype("f4"))
        for g,T in tri.items():
            T=np.concatenate(T); key=os.path.join(CD,g+"_"+hashlib.md5(T.tobytes()+repr((H,LO.tolist(),"surface")).encode()+open(os.path.abspath(__file__),"rb").read()).hexdigest()+".npz")
            if os.environ.get("V2_KEEP","1")!="0" and os.path.exists(key): z=np.load(key); s.g[g]=(np.ascontiguousarray(z["D"]),z["lo"]); continue
            [os.remove(os.path.join(CD,f)) for f in os.listdir(CD) if f.startswith(g+"_")]
            a=np.floor((np.maximum(T.reshape(-1,3).min(0),LO)-LO-10)/H).clip(0).astype(int); b=np.minimum(np.ceil((np.minimum(T.reshape(-1,3).max(0),HI)-LO+10)/H).astype(int),N); lo=LO+a*H
            C=np.zeros(b-a,"i2"); _fill(C,T.astype("f8"),lo,H); B=np.cumsum(C,2,dtype="i2")>0; del C
            D=ndimage.distance_transform_edt(~B).astype("f4"); D-=ndimage.distance_transform_edt(B).astype("f4"); D-=np.where(B,-.5,.5).astype("f4"); s.g[g]=(D*H,lo); np.savez(key,D=s.g[g][0],lo=lo)
    def dist(s,P,pose=(0.,0.),groups=None):
        """distance to the nearest solid (minus inside) and its direction, at points P, in this pose"""
        d=np.full(len(P),99.); G=np.zeros((len(P),3)); who=np.full(len(P),"",object)
        for g,(D,lo) in s.g.items():
            if groups and g not in groups: continue
            R,c=motion(g,pose); Q=(P-c)@R; q=((Q-lo)/H).T; ok=((q>=1)&(q<=np.array(D.shape)[:,None]-2)).all(0)
            if not ok.any(): continue
            v=np.full(len(P),99.); v[ok]=ndimage.map_coordinates(D,q[:,ok],order=1); m=v<d
            if not m.any(): continue
            e=np.zeros((len(P),3)); mm=m&ok
            for k in range(3): u=np.zeros((3,1)); u[k]=1; e[mm,k]=(ndimage.map_coordinates(D,q[:,mm]+u,order=1)-ndimage.map_coordinates(D,q[:,mm]-u,order=1))/(2*H)
            d[m]=v[m]; G[m]=(e@R.T)[m]; who[m]=g
        return d,G,who
def _rot(a): c,s=np.cos(a),np.sin(a); return np.array([[c,0,-s],[0,1,0],[s,0,c]])      # turns x towards z
def motion(g,pose):
    """(R,c): a point p of group g at rest stands at R p + c when the knee is bent pose[0] degrees and the ankle turned pose[1]"""
    k,a=np.radians(pose[0]),np.radians(pose[1]); K,A=np.array([0,0,L.KNEE_Z]),np.array([0,0,L.ANKLE_Z])
    def about(R,p): return R,p-R@p
    def drive(T,E,J,t):
        T=np.array([T[0],0,T[1]]); e0=np.array([E[0],0,E[1]]); e1=_rot(t)@(e0-J)+J; f=lambda v:np.arctan2(v[2],v[0]); q=f(e1-T)-f(e0-T); R=_rot((q+np.pi)%(2*np.pi)-np.pi); return R,T,e0,e1
    if g=="thigh": return about(_rot(k),K)
    if g=="foot": return about(_rot(a),A)
    if g in("kbody","krod"): R,T,e0,e1=drive(L.K_TRUN,L.K_EYE,K,k)
    elif g in("abody","arod"): R,T,e0,e1=drive(L.A_TRUN,L.A_EYE,A,a)
    else: return np.eye(3),np.zeros(3)
    return about(R,T) if g.endswith("body") else (R,e1-R@e0)
def moved(g,pose,p): R,c=motion(g,pose); return np.asarray(p,float)@R.T+c
def turned_dir(g,pose,d): return motion(g,pose)[0]@np.asarray(d,float)
def resample(P,n): s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; return np.stack([np.interp(np.linspace(0,s[-1],n),s,P[:,k]) for k in range(3)],1)
def length(P): return np.linalg.norm(np.diff(P,axis=0),axis=1).sum()
def radius(P,step=1.5,skip=0.):
    """tightest bend along the chain, measured over about three steps, leaving out `skip` mm at both ends"""
    Q=resample(P,max(6,int(length(P)/step))); a=np.diff(Q,axis=0); l=np.linalg.norm(a,axis=1); w=np.arccos(np.clip((a[1:]*a[:-1]).sum(1)/(l[1:]*l[:-1]),-1,1))/((l[1:]+l[:-1])/2); c=np.cumsum(l)[:-1]; m=(c>=skip)&(c<=l.sum()-skip); m=m if m.any() else m|True; return float(1/max(w[m].max(),1e-6))
KS=400.          # how hard a step resists being stretched
@nb.njit(cache=True)
def _near(D,lo,h,x,y,z,g):
    """distance and its slope at one point of one grid"""
    a=(x-lo[0])/h; b=(y-lo[1])/h; c=(z-lo[2])/h; i=int(np.floor(a)); j=int(np.floor(b)); k=int(np.floor(c))
    if i<0 or j<0 or k<0 or i>=D.shape[0]-1 or j>=D.shape[1]-1 or k>=D.shape[2]-1: return 99.
    a-=i; b-=j; c-=k; v=0.; g[0]=0.; g[1]=0.; g[2]=0.
    for p in(0,1):
        for q in(0,1):
            for r in(0,1):
                d=D[i+p,j+q,k+r]; u=a if p else 1-a; w=b if q else 1-b; t=c if r else 1-c; v+=d*u*w*t; g[0]+=(1 if p else -1)*d*w*t; g[1]+=(1 if q else -1)*d*u*t; g[2]+=(1 if r else -1)*d*u*w
    g[0]/=h; g[1]/=h; g[2]/=h; return v
@nb.njit(cache=True)
def _energy(Q,G,h,R,near,KS,pull,need,wc,Ds,los,Rm,cm,gh,OQ,Or,r,SI,SP,SW):
    n=len(Q); G[:]=0.; e=0.; g=np.zeros(3); b=np.zeros(3); v3=np.zeros(3)
    for i in range(n-1):
        for k in range(3): v3[k]=Q[i+1,k]-Q[i,k]
        l=np.sqrt(v3[0]**2+v3[1]**2+v3[2]**2)+1e-9; u=l/h-1; e+=KS*u*u+pull*l; f=2*KS*u/h/l+pull/l
        for k in range(3): G[i+1,k]+=f*v3[k]; G[i,k]-=f*v3[k]
    for i in range(1,n-1):
        m=0.
        for k in range(3): b[k]=Q[i-1,k]-2*Q[i,k]+Q[i+1,k]; m+=b[k]*b[k]
        m=np.sqrt(m)+1e-9; k_=m/h**2; o=max(k_*R[i]*1.08-1,0.); e+=.05*h*(R[i]*k_)**2+60*o*o; c=(R[i]**2*k_*h*.1+129.6*o*R[i])/h**2/m
        for k in range(3): G[i-1,k]+=c*b[k]; G[i,k]-=2*c*b[k]; G[i+1,k]+=c*b[k]
    for i in range(n):
        if near[i]: continue
        for t in range(len(Ds)):
            M=Rm[t]; x=Q[i,0]-cm[t,0]; y=Q[i,1]-cm[t,1]; z=Q[i,2]-cm[t,2]
            v=_near(Ds[t],los[t],gh,x*M[0,0]+y*M[1,0]+z*M[2,0],x*M[0,1]+y*M[1,1]+z*M[2,1],x*M[0,2]+y*M[1,2]+z*M[2,2],g)
            if v<need:
                o=need-v; e+=wc*o*o
                for k in range(3): G[i,k]-=2*wc*o*(M[k,0]*g[0]+M[k,1]*g[1]+M[k,2]*g[2])
        for t in range(len(OQ)):
            x=Q[i,0]-OQ[t,0]; y=Q[i,1]-OQ[t,1]; z=Q[i,2]-OQ[t,2]; w=r+Or[t]+.15
            if abs(x)<w and abs(y)<w and abs(z)<w:
                d=np.sqrt(x*x+y*y+z*z)+1e-9
                if d<w: o=w-d; e+=.5*wc*o*o; f=wc*o/d; G[i,0]-=f*x; G[i,1]-=f*y; G[i,2]-=f*z
    for t in range(len(SI)):
        for k in range(3): v=Q[SI[t],k]-SP[t,k]; e+=SW[t]*v*v; G[SI[t],k]+=2*SW[t]*v
    return e
def relax(F,P,h,fix,r,R,pose=(0.,0.),soft=(),others=(),gap=.35,free_near=6.,pull=0.,it=250,wc=6.,groups=None):
    """moves the points of P (those in `fix` stay) until the steps are h long, no bend is tighter than R and nothing solid is nearer than r+gap.
    soft: (index, point, weight). others: (points, their half thickness) of wires already laid. free_near: mm at both ends that may touch their own socket"""
    n=len(P); R=np.broadcast_to(np.asarray(R,float),(n,)).copy(); mv=np.array([i for i in range(n) if i not in fix]); near=np.minimum(np.arange(n),np.arange(n)[::-1])*h<free_near
    gs=[g for g in F.g if not groups or g in groups]; Ds=nb.typed.List([F.g[g][0] for g in gs]); los=np.array([F.g[g][1] for g in gs],float); M=[motion(g,pose) for g in gs]; Rm=np.array([m[0] for m in M],float); cm=np.array([m[1] for m in M],float)
    a,b=P.min(0)-25,P.max(0)+25; O_=[(resample(q,max(2,int(length(q)/1.))),ro) for q,ro in others]; O_=[(q[((q>a)&(q<b)).all(1)],ro) for q,ro in O_]; OQ=np.concatenate([q for q,_ in O_]) if O_ else np.zeros((0,3)); Or=np.concatenate([np.full(len(q),float(ro)) for q,ro in O_]) if O_ else np.zeros(0)
    SI=np.array([s[0] for s in soft],np.int64); SP=np.array([s[1] for s in soft],float).reshape(-1,3); SW=np.array([s[2] for s in soft],float); G=np.zeros((n,3)); Q=np.array(P,float)
    def f(x): Q[mv]=x.reshape(-1,3); e=_energy(Q,G,h,R,near,KS,pull,r+gap,wc,Ds,los,Rm,cm,H,OQ,Or,r,SI,SP,SW); return e,G[mv].ravel()
    s=optimize.minimize(f,P[mv].ravel(),jac=True,method="L-BFGS-B",options=dict(maxiter=it*4,maxfun=it*5,maxcor=25,ftol=1e-9)); Q=np.array(P,float); Q[mv]=s.x.reshape(-1,3); return Q
def bends(n,h,R,Rb,brk): s=np.minimum(np.arange(n),np.arange(n)[::-1])*h; return np.where(s<brk,Rb,R)      # near a plug the wires run loose side by side: there each wire counts, not the bundle
def ends(A,dA,B,dB,h,st): u=lambda v:np.asarray(v,float)/np.linalg.norm(v); k=max(2,int(round(st/h))+1); a=[np.asarray(A,float)+u(dA)*h*i for i in range(k)]; b=[np.asarray(B,float)+u(dB)*h*i for i in range(k)]; return a,b
def route(F,A,dA,B,dB,via=(),r=1.,R=5.,hold=(),slack=0.,step=1.6,straight=2.5,pose=(0.,0.),Rb=None,brk=14.,**k):
    """hold: (point, direction) places where a clip fixes the wire. The hints in `via` let go at the end. slack: extra length, mm"""
    a,b=ends(A,dA,B,dB,step,straight); pts=[a[-1],*[np.asarray(p,float) for p in via],b[-1]]
    if hold:      # each clip stands between the hints nearest to it: the caller gives via in order with clips marked by the same point
        pass
    W=np.array(pts); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(W,axis=0),axis=1))]; n=max(8,int(s[-1]/step)); M=resample(W,n); P=np.vstack([a[:-1],M,b[::-1][1:]]); na=len(a)-1
    ix=[(na+int(round(q/s[-1]*(n-1))),W[i]) for i,q in enumerate(s)][1:-1]; H_=[(np.asarray(p,float),np.asarray(d,float)/np.linalg.norm(d)) for p,d in hold]; hx={}
    for p,d in H_:
        i=min(ix,key=lambda q:np.linalg.norm(q[1]-p))[0]; e=P[min(i+2,len(P)-1)]-P[max(i-2,0)]; d=d if d@e>0 else -d
        for j in(-1,0,1): hx[i+j]=p+d*step*j
    fix=set(range(len(a)))|set(range(len(P)-len(b),len(P)))|set(hx); P=P.copy()
    for i,p in hx.items(): P[i]=p
    for w,it in((3.,120),(.25,150),(0.,260)):
        h=length(P)/(len(P)-1); Q=relax(F,P,h if w else h+slack/(len(P)-1),fix,r,bends(len(P),h,R,Rb or R,brk),pose,[(i,p,w) for i,p in ix if w and i not in fix],pull=.05 if not slack or w else 0.,it=it,**k); P=Q
    return P
def settle(F,P,A,dA,B,dB,r,R,pose,L0,hold=(),st=2.5,Rb=None,brk=14.,**k):
    """the wire P (its shape one small turn earlier) after its ends went to A and B, its length brought back to L0; hold: indices that stay on the shank"""
    h=L0/(len(P)-1); a,b=ends(A,dA,B,dB,h,st); n=len(P); i0=max([len(a)-1]+[i for i in hold if i<n//2]); i1=min([n-len(b)]+[i for i in hold if i>=n//2]); w=np.clip((np.arange(n)-i0)/max(1,i1-i0),0,1)[:,None]
    Q=P+(1-w)*(a[-1]-P[len(a)-1]) *(0 if hold else 1)+w*(b[-1]-P[n-len(b)]); Q[:len(a)]=a; Q[len(P)-len(b):]=b[::-1]; fix=set(range(len(a)))|set(range(len(P)-len(b),len(P)))|set(hold); return relax(F,Q,h,fix,r,bends(n,h,R,Rb or R,brk),pose,**k)
def report(F,P,r,pose=(0.,0.),skip=6.,groups=None):
    """(tightest bend, smallest gap to a solid outside `skip` mm of the ends, where, which group, longest stretch in %)"""
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; m=(s>skip)&(s<s[-1]-skip); d,_,w=F.dist(P,pose,groups); d=np.where(m,d,99.); i=int(d.argmin()); return radius(P),float(d[i]-r),P[i].round(1).tolist(),w[i]
