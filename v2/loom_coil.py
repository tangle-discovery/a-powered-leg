"""python v2/loom_coil.py [turns ri ro]     the thigh's flat cable as one coil round the knee axis, under the round cap: inner end clipped to the shaft's end cap (turns with the thigh), outer end to the frame.
An elastic line of fixed length in the coil's plane, straight when free; it may not enter the hub, the rim or its own next turn. Knee 0 to 113 degrees and back, wound either way (flexion winds it up, or lets it out).
Not in it: friction (the coil may stick where it lies on the rim), weight, the taped wires' own stiffness across the plane. Across the plane it is held by the two walls beside it. The wall test: a coil lying on a rim of known radius must show that radius. Nothing here has been built. Writes v2/loom_coil.json."""
import sys,os,json; os.environ.setdefault("OMP_NUM_THREADS","1"); import numpy as np, numba as nb
_h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,_h); import loom_rod as R
D=.8; HUB,RIM=13.4,22.; END=113
@nb.njit(cache=True)
def energy(P,h,EI,KS,KC,hub,rim,d,skip,k0):
    n=len(P); g=np.zeros((n,2)); e=0.
    for i in range(1,n-1):                # the curl it was formed with: bending counts from there
        ax=P[i,0]-P[i-1,0]; ay=P[i,1]-P[i-1,1]; bx=P[i+1,0]-P[i,0]; by=P[i+1,1]-P[i,1]; c=EI*k0[i]/h**2; e+=.5*EI*k0[i]**2*h-c*(ax*by-ay*bx)
        g[i-1,0]+=c*by; g[i-1,1]-=c*bx; g[i,0]-=c*(by+ay); g[i,1]+=c*(ax+bx); g[i+1,0]+=c*ay; g[i+1,1]-=c*ax
    for i in range(1,n-1):
        kx=(P[i-1,0]-2*P[i,0]+P[i+1,0]); ky=(P[i-1,1]-2*P[i,1]+P[i+1,1]); e+=.5*EI*(kx*kx+ky*ky)/h**3; c=EI/h**3
        g[i-1,0]+=c*kx; g[i,0]-=2*c*kx; g[i+1,0]+=c*kx; g[i-1,1]+=c*ky; g[i,1]-=2*c*ky; g[i+1,1]+=c*ky
    for i in range(n-1):
        x=P[i+1,0]-P[i,0]; y=P[i+1,1]-P[i,1]; l=np.sqrt(x*x+y*y); t=KS*(l-h)/h; e+=.5*KS*(l-h)**2/h; g[i,0]-=t*x/l; g[i,1]-=t*y/l; g[i+1,0]+=t*x/l; g[i+1,1]+=t*y/l
    for i in range(n):
        r=np.sqrt(P[i,0]**2+P[i,1]**2)
        for q,s in((r-rim+d/2,1.),(hub+d/2-r,-1.)):
            if q>0: e+=.5*KC*h*q*q; g[i,0]+=KC*h*q*s*P[i,0]/r; g[i,1]+=KC*h*q*s*P[i,1]/r
        for j in range(i+skip,n-1):      # its own next turn: point against piece
            ax=P[j,0]; ay=P[j,1]; bx=P[j+1,0]-ax; by=P[j+1,1]-ay; w=((P[i,0]-ax)*bx+(P[i,1]-ay)*by)/(bx*bx+by*by)
            if w<0 or w>1: continue
            x=P[i,0]-ax-w*bx; y=P[i,1]-ay-w*by; l=np.sqrt(x*x+y*y)
            if l<d and l>1e-9:
                f=KC*h*(d-l); e+=.5*KC*h*(d-l)**2; g[i,0]-=f*x/l; g[i,1]-=f*y/l; g[j,0]+=f*(1-w)*x/l; g[j,1]+=f*(1-w)*y/l; g[j+1,0]+=f*w*x/l; g[j+1,1]+=f*w*y/l
    return e,g
@nb.njit(cache=True)
def stiffness(P,h,EI,KS,KC,hub,rim,d,skip,k0):
    """the parts of the second derivative that cannot be negative: bending, stretch along the line, contact along its normal"""
    n=len(P); H=np.zeros((2*n,2*n)); c=EI/h**3; w3=np.array([1.,-2.,1.])
    for i in range(1,n-1):
        for a in range(3):
            for b in range(3):
                for k in(0,1): H[2*(i-1+a)+k,2*(i-1+b)+k]+=c*w3[a]*w3[b]
    def_=np.zeros(2)
    for i in range(n-1):
        def_[0]=P[i+1,0]-P[i,0]; def_[1]=P[i+1,1]-P[i,1]; l=np.sqrt(def_[0]**2+def_[1]**2); t=def_/l
        for k in(0,1):
            for m in(0,1):
                v=KS/h*(t[k]*t[m]+max(0.,1-h/l)*((1. if k==m else 0.)-t[k]*t[m])); H[2*i+k,2*i+m]+=v; H[2*i+2+k,2*i+2+m]+=v; H[2*i+k,2*i+2+m]-=v; H[2*i+2+k,2*i+m]-=v
    for i in range(n):
        r=np.sqrt(P[i,0]**2+P[i,1]**2); u=P[i]/r
        if r-rim+d/2>0 or hub+d/2-r>0:
            for k in(0,1):
                for m in(0,1): H[2*i+k,2*i+m]+=KC*h*u[k]*u[m]
        for j in range(i+skip,n-1):
            b=P[j+1]-P[j]; w=((P[i]-P[j])*b).sum()/(b*b).sum()
            if w<0 or w>1: continue
            x=P[i]-P[j]-w*b; l=np.sqrt((x*x).sum())
            if l<d and l>1e-9:
                u=x/l; ii=(i,j,j+1); cc=(1.,-(1-w),-w)
                for a in range(3):
                    for q in range(3):
                        for k in(0,1):
                            for m in(0,1): H[2*ii[a]+k,2*ii[q]+m]+=KC*h*cc[a]*cc[q]*u[k]*u[m]
    return H
def relax(P,*a):
    """Newton steps, damped until the energy falls; the two points at each end stay"""
    P=P.copy(); e,g=energy(P,*a); mu=1e-4
    for it in range(120):
        G=g[2:-2].ravel(); m=np.abs(G).max()
        if m<2e-5: break
        H=stiffness(P,*a)[4:-4,4:-4]; x=np.linalg.solve(H+mu*np.eye(len(H)),-G).reshape(-1,2); x*=min(1.,.6/np.abs(x).max()); Q=P.copy(); Q[2:-2]+=x; e1,g1=energy(Q,*a)
        if e1<=e+1e-12: P,e,g=Q,e1,g1; mu=max(mu*.3,1e-7)
        else:
            mu*=8
            if mu>1e6: break
    return P,float(np.abs(g[2:-2]).max())
def spiral(turns,ri,ro,p,n):
    a=np.linspace(0,1,4000); w=2*np.pi*turns*a; r=ri+(ro-ri)*a**p; q=np.c_[r*np.cos(w),r*np.sin(w)]; s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]; L=s[-1]; return L,np.c_[np.interp(np.linspace(0,L,n),s,q[:,0]),np.interp(np.linspace(0,L,n),s,q[:,1])],w[-1]
def solve(turns,ri,ro,sense,EI,n=141,step=4.,KC=200.,fill=1.,formed=None,d=D):
    """turns: at knee 0. sense +1: flexion adds turns. fill < 1: a longer cable, fuller towards the rim. formed: the knee angle at which it lies without bending stress (the spiral of the same length there); None: straight when free"""
    L,P,b=spiral(turns,ri,ro,fill,n); h=L/(n-1); tb=np.array([-np.sin(b),np.cos(b)]); B=ro*np.array([np.cos(b),np.sin(b)]); skip=int(12/h); out=[]; k0=np.zeros(n)
    if formed is not None:
        lo,hi=.15,6.; t=turns+sense*formed/360
        for _ in range(50):
            p=(lo*hi)**.5
            if spiral(t,ri,ro,p,9)[0]>L: lo=p
            else: hi=p
        q=spiral(t,ri,ro,p,n)[1]; c=(q[:-2]-2*q[1:-1]+q[2:])/h**2; u=(q[2:]-q[:-2])/2/h; k0[1:-1]=np.clip(u[:,0]*c[:,1]-u[:,1]*c[:,0],0,1/12.)
    up=[*np.arange(0,END-1,step),END-1,END]
    for k in[*up,*up[-2::-1]]:
        t=-sense*np.radians(k); A=ri*np.array([np.cos(t),np.sin(t)]); ta=np.array([-np.sin(t),np.cos(t)]); P[0],P[1],P[-2],P[-1]=A,A+h*ta,B-h*tb,B
        P,left=relax(P,h,EI,400.,KC,HUB,RIM,d,skip,k0); out.append((float(k),P.copy(),left))
    return L,h,out
def pitch(P,h):
    """least distance between the middles of two turns, point against piece"""
    m=99.; skip=int(12/h)
    for i in range(len(P)-skip-1):
        A,b=P[i+skip:-1],np.diff(P[i+skip:],axis=0); w=np.clip(((P[i]-A)*b).sum(1)/(b*b).sum(1),0,1); m=min(m,np.linalg.norm(P[i]-A-w[:,None]*b,axis=1).min())
    return round(float(m),2)
HOLE=(-31.,487.); YC=49.62                                                     # the hole asked for in the left frame; the middle of the cable's width
def in_leg(P,ro):
    """the coil in the leg: bending the knee turns the thigh from the front towards the top, so the coil runs outwards the other way round; its outer end points straight at the hole"""
    x,z=HOLE[0],HOLE[1]-500; q=np.hypot(x,z); f=np.arctan2(z,x)+np.arccos(ro/q); a=np.arctan2(P[-1,1],P[-1,0]); Q=P*np.array([1,-1]); w=f+a; c,s=np.cos(w),np.sin(w); return np.c_[c*Q[:,0]-s*Q[:,1],np.full(len(P),YC),500+s*Q[:,0]+c*Q[:,1]]
def rows(L,h,out,EI):
    T=[]; m=len(out)//2
    for i,(k,P,left) in enumerate(out):
        c=(P[:-2]-2*P[1:-1]+P[2:])/h**2; t=(P[2:]-P[:-2])/2/h; kap=t[:,0]*c[:,1]-t[:,1]*c[:,0]; r=np.linalg.norm(P,axis=1); T.append(dict(knee=k,back=i>m,pitch=pitch(P,h),bend=round(1/np.abs(kap).max(),2),bend_place=round(float(np.abs(kap).argmax()/len(kap)),2),reverse=bool(kap.min()<-1e-3),hub_room=round(float(r[3:].min()-D/2-HUB),2),rim_room=round(float(RIM-D/2-r[:-3].max()),2),out_back=round(float(np.linalg.norm(P-out[-1-i][1],axis=1).max()),2),left=round(left,5),kap=kap))
    K=np.array([q.pop("kap") for q in T]); return T,float((K.max(0)-K.min(0)).max())
if __name__=="__main__":
    EI=R.stiff(dict(id="",wire=D,n=4))[0]; a=[float(v) for v in sys.argv[1:4]]; cases=[tuple(a)] if a else [(t,14.2,21.4) for t in(1.5,1.8,2.1,2.4)]; res=[]
    for t,ri,ro in cases:
        for sense in((1,) if a else (1,-1)):
            L,h,out=solve(t,ri,ro,sense,EI); T,dk=rows(L,h,out,EI); r=dict(turns=t,ri=ri,ro=ro,flexion="winds up" if sense>0 else "lets out",length=round(L,1),EI=round(EI,2),bend=min(q["bend"] for q in T),change_as_radius=round(1/dk,1),reverses=any(q["reverse"] for q in T),hub_room=min(q["hub_room"] for q in T),rim_room=min(q["rim_room"] for q in T),out_back=max(q["out_back"] for q in T),left=max(q["left"] for q in T)); print(r,flush=True); res.append(dict(r,poses=T,paths={str(int(k)):in_leg(P,ro).round(3).tolist() for k,P,_ in out[:len(out)//2+1]} if sense>0 else {}))
    json.dump(res,open(_h+"/loom_coil.json","w"))
