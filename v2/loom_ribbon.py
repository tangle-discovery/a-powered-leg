"""python v2/loom_ribbon.py     what the thigh's flat cable does when its loop is pushed sideways, out of its own plane, by a finger or a fold of cloth, and let go again.
The ribbon as an elastic rod in space with its own width direction: soft over its flat side (EI1), stiff over its edge (EI2), soft in twist (GJ). Shapes from v2/loom_roll.json at knee 0, 60 and 113 degrees; the loop's outermost point is moved 2, 4 and 6 mm along y, then freed.
Asked: does it come back into its plane, how hard must one push, and does the pushed shape touch something. Friction, weight and contact forces are not in it. EI1 from v2/loom_rod.py; EI2 and GJ are assumed and varied. Nothing here has been built. Writes v2/loom_ribbon.json."""
import sys,os,json; os.environ.setdefault("OMP_NUM_THREADS","1"); import numpy as np, numba as nb; from scipy.optimize import minimize
_h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,_h); import loom_rod as R, loom_route as W
@nb.njit(cache=True)
def frames(P):
    """width directions carried along the curve without turning, from y at the start"""
    n=len(P)-1; T=np.zeros((n,3)); l=np.zeros(n); U=np.zeros((n,3))
    for i in range(n): d=P[i+1]-P[i]; l[i]=np.sqrt((d*d).sum()); T[i]=d/l[i]
    u=np.array([0.,1.,0.]); u=u-T[0]*(u*T[0]).sum(); U[0]=u/np.sqrt((u*u).sum())
    for i in range(1,n): c=np.cross(T[i-1],T[i]); q=1+(T[i-1]*T[i]).sum(); u=U[i-1]; u=u+np.cross(c,u)+np.cross(c,np.cross(c,u))/q; u=u-T[i]*(u*T[i]).sum(); U[i]=u/np.sqrt((u*u).sum())
    return T,l,U
@nb.njit(cache=True)
def energy(x,fix,n,h,E1,E2,GJ,KS,at,yt,kp):
    P=np.empty((n,3)); P[:2]=fix[:2]; P[-2:]=fix[2:]; m=n-4; P[2:-2]=x[:3*m].copy().reshape(m,3); T,l,U=frames(P); a=np.zeros(n-1); a[1:-1]=x[3*m:]
    w=np.array([0.,1.,0.]); t=T[-1]; w=w-t*(w*t).sum(); w/=np.sqrt((w*w).sum()); a[-1]=np.arctan2((np.cross(U[-1],w)*t).sum(),(U[-1]*w).sum()); e=0.
    for i in range(n-1): e+=.5*KS*(l[i]-h)**2/h
    for i in range(1,n-1):
        kb=2*np.cross(T[i-1],T[i])/(1+(T[i-1]*T[i]).sum()); k1=0.; k2=0.
        for j in(i-1,i): c,s=np.cos(a[j]),np.sin(a[j]); m1=c*U[j]+s*np.cross(T[j],U[j]); m2=np.cross(T[j],m1); k1+=.5*(kb*m1).sum(); k2+=.5*(kb*m2).sum()      # about the width: soft; about the flat side's normal: stiff
        e+=.5*(E1*k1*k1+E2*k2*k2)/h+.5*GJ*(a[i]-a[i-1])**2/h
    return e+.5*kp*(P[at,1]-yt)**2
@nb.njit(cache=True)
def grad(x,fix,n,h,E1,E2,GJ,KS,at,yt,kp):
    g=np.empty(len(x)); d=1e-5
    for i in range(len(x)): v=x[i]; x[i]=v+d; a=energy(x,fix,n,h,E1,E2,GJ,KS,at,yt,kp); x[i]=v-d; b=energy(x,fix,n,h,E1,E2,GJ,KS,at,yt,kp); x[i]=v; g[i]=(a-b)/(2*d)
    return g
def relax(x,a): 
    for _ in range(3): x=minimize(lambda v:energy(v,*a),x,jac=lambda v:grad(v.copy(),*a),method="L-BFGS-B",options=dict(maxiter=3000,maxfun=4000,ftol=1e-14,gtol=1e-6)).x
    return x
if __name__=="__main__":
    J=json.load(open(_h+"/loom_roll.json")); n=41; Y0=J["y"]; E0=R.stiff(dict(id="",wire=J["wire"],n=4))[0]; F=W.Field(skip=("loom",)); out=[]
    for th in("0","60","113"):
        Q=W.resample(np.array(J["paths"][th]),n); h=np.linalg.norm(np.diff(Q,axis=0),axis=1).mean(); ax=np.array([0,Y0,500.]); m=n//2; far=int(np.argmin(((Q[1:-1]-Q[:-2])/h*(Q[2:]-Q[1:-1])/h).sum(1)))+1
        for f1,E2,GJ in((1,200.,.75),(1,2000.,.75),(1,2000.,.2),(.3,2000.,.75),(4,2000.,.75)):
            E1=E0*f1; G=GJ*E1; fix=np.vstack([Q[:2],Q[-2:]]); x=np.r_[Q[2:-2].ravel(),np.zeros(n-3)]; base=(fix,n,h,E1,E2,G,2000.); x=relax(x+1e-3*np.random.default_rng(1).normal(size=len(x)),(*base,far,Y0,0.)); P0=x[:3*(n-4)].reshape(-1,3); own=float(np.abs(P0[:,1]-Y0).max())
            for s in(2.,4.,6.,-2.,-4.,-6.):
                z=x.copy()
                for q in np.linspace(0,s,5)[1:]: z=relax(z,(*base,far,Y0+q,50.))
                P=z[:3*(n-4)].reshape(-1,3); N=50*(Y0+s-P[far-2,1]); d,_,g=F.dist(P,(float(th),0.)); i=d.argmin(); b=relax(z.copy(),(*base,far,Y0,0.)); B=b[:3*(n-4)].reshape(-1,3)
                out.append(dict(knee=int(th),EI1=round(E1,1),EI2=E2,GJ=round(G,1),own_plane_off_mm=round(own,3),pushed_mm=s,reached_mm=round(float(P[far-2,1]-Y0),2),force_N=round(float(N),3),room_mm=round(float(d[i]),2),nearest=str(g[i]),comes_back_to_mm=round(float(np.linalg.norm(B-P0,axis=1).max()),3))); print(out[-1],flush=True)
    json.dump(out,open(_h+"/loom_ribbon.json","w"),indent=1); print("worst return",max(o["comes_back_to_mm"] for o in out),"mm; least force",min(abs(o["force_N"]) for o in out),"N")
