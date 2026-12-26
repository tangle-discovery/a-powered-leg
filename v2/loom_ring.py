"""python v2/slot.py check python v2/loom_ring.py     the motor leads as a flat copper ribbon lying loosely round the drive's trunnion, as in a car's steering wheel: how much does the copper bend when the drive rocks? About six minutes. Writes v2/loom_ring.json.
The ribbon: six loose layers for each phase, each one sheet of rolled annealed copper 0.018 x 6.6 between polyimide films, 0.098 thick with glue, 7.6 wide; three phases on each other, 1.76 thick. One end sits on the drive's body, the other on the right side frame.
In the plane: an elastic strip, flat when free, held in direction at both ends, between two round walls, without friction. The drive turns by the angles of v2/layout.py; the axis is moved 0.12 (ankle, twice the frame's figure) or 0.3 mm (knee) in four directions besides.
In space: the same strip with its own width direction (energy of v2/loom_ribbon.py); the frame's end is tilted and moved by twice what the frame's owner computed for the right frame, and 0.05 degrees of play in the bushes. The edge of one layer is about 6000 times as stiff as its flat side ((7.6/0.098)^2), twisting 1.5 times (4G/E of a thin strip). Smaller ratios are computed beside it: the strain at the edge FALLS as the edge gets stiffer, because the strip then twists out of the way.
Twisting stretches the edges too: (half width x twist)^2 / 2, written beside.
Strain = change of curvature x (half the copper's thickness + how far the copper lies off the middle of its layer). 0.005 off is assumed.
NO life is given: at these strains the formula of v2/loom_life.py runs far outside its data. NASA (https://ntrs.nasa.gov/citations/20210023847) had a flat harness in a rolling loop break after about a tenth of its 30,000 bends: two copper layers off the middle, copper thicker than ordered, narrow tracks. So a bending test comes first, and the ribbon is changed every year. Nothing here has been built."""
import sys,os,json,numpy as np,numba as nb; _h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,_h); import loom_ribbon as B,loom_route as W; from scipy.optimize import minimize
HALF,OFF=.009,.005
# angles count from the front (+x) over the top (+z); r: middle of the stack
JOINT=dict(knee=dict(axis=W.L.K_TRUN,start=262.2,end=465,r=(16.3,20.5),tip=-8.,wall=(14.,22.),shift=.3,poses=(0,20,40,60,90,112),walking=(0,20,40,62)),ankle=dict(axis=W.L.A_TRUN,start=325,end=210,r=(15.,18.),tip=-12.,wall=(13.6,20.6),shift=.12,poses=(-20,-10,0,10,20),walking=(-20,-10,0,10)))
TILT=dict(knee=(("each step",.23,.21,.1),("once: test load, dead motor",.51,.41,.24)),ankle=(("each step",.07,.15,.05),("once: test load",.11,.35,.15)))
def turn(j,p): R=W.motion("kbody" if j=="knee" else "abody",(p,0.) if j=="knee" else (0.,p))[0]; return float(np.degrees(np.arctan2(R[2][0],R[0][0])))      # positive: from x towards z, as the angles here
def solve(ri,ro,turns,poses,n=120,gap=.8,tip=0.):
    # tip: the far end's direction, in degrees, turned away from the circle (less than zero: bent less)
    a,b=ri+gap,ro-gap; th=np.linspace(0,2*np.pi*turns,n+1); r=np.linspace(a+.4,b-.4,n+1); X=np.c_[r*np.cos(th),r*np.sin(th)]; d=np.diff(X,axis=0); L=np.hypot(*d.T).sum(); h=L/n; ps=np.unwrap(np.arctan2(d[:,1],d[:,0])); out=[]; P0,P1=X[0].copy(),X[-1].copy(); e0,e1=np.pi/2,th[-1]+np.pi/2+np.radians(tip)
    def fg(q,p0,e0_,k):
        c,s=np.cos(q),np.sin(q); x=p0[0]+h*np.r_[0,np.cumsum(c)]; y=p0[1]+h*np.r_[0,np.cumsum(s)]; R=np.hypot(x,y); dq=np.diff(q); E=.5*(dq**2).sum()/h; g=np.zeros(n); g[1:]+=dq/h; g[:-1]-=dq/h
        E+=.5*k*((x[-1]-P1[0])**2+(y[-1]-P1[1])**2); gx=np.zeros(n+1); gy=np.zeros(n+1); gx[-1]+=k*(x[-1]-P1[0]); gy[-1]+=k*(y[-1]-P1[1])
        o=np.maximum(R-b,0)-np.maximum(a-R,0); kw=k*.02; E+=.5*kw*(o**2).sum(); gx+=kw*o*x/R; gy+=kw*o*y/R
        u=q[0]-e0_; v=q[-1]-e1; E+=(u*u+v*v)/h; g[0]+=2*u/h; g[-1]+=2*v/h      # half a piece lies between each clamp and the first and last direction: it bends like the rest
        Gx=np.cumsum(gx[::-1])[::-1][1:]; Gy=np.cumsum(gy[::-1])[::-1][1:]; g+=h*(-s*Gx+c*Gy); return E,g
    q=ps.copy(); K=[]; W=[]
    for t,dx,dz in poses:
        t=np.radians(t); p0=np.array([np.cos(t)*P0[0]-np.sin(t)*P0[1]+dx,np.sin(t)*P0[0]+np.cos(t)*P0[1]+dz])
        for k in(1e-1,1.,10.): q=minimize(fg,q,args=(p0,e0+t,k),jac=True,method='L-BFGS-B',options=dict(maxiter=20000,maxfun=30000,ftol=1e-15,gtol=1e-9)).x
        K.append(np.r_[2*(q[0]-e0-t),np.diff(q),2*(e1-q[-1])]/h); c=np.cumsum(np.cos(q))*h+p0[0]; s=np.cumsum(np.sin(q))*h+p0[1]; R=np.hypot(c,s); W.append((R.min(),R.max(),np.hypot(c[-1]-P1[0],s[-1]-P1[1]),np.vstack([p0,np.c_[c,s]])))
    K=np.array(K); return L,K,W
frames=B.frames
@nb.njit
def EN(x,fix,n,h,E1,E2,GJ,KS,w1):
    """energy of the strip as in v2/loom_ribbon.py (the two agree to 1e-15), written out number by number so that it is quick; w1: width direction at the far end"""
    e=0.; m=n-4; ux=uy=uz=0.; t0=t1=t2=0.; ap=0.; s3x=s3y=s3z=0.
    p0,p1,p2=fix[0,0],fix[0,1],fix[0,2]; pk1x=pk1y=pk1z=0.; pk2x=pk2y=pk2z=0.
    for i in range(n-1):
        j=i+1
        if j<2: q0,q1,q2=fix[j,0],fix[j,1],fix[j,2]
        elif j>=n-2: q0,q1,q2=fix[j-n+4,0],fix[j-n+4,1],fix[j-n+4,2]
        else: k=3*(j-2); q0,q1,q2=x[k],x[k+1],x[k+2]
        a0,a1,a2=q0-p0,q1-p1,q2-p2; l=(a0*a0+a1*a1+a2*a2)**.5; a0/=l; a1/=l; a2/=l; e+=.5*KS*(l-h)**2/h; p0,p1,p2=q0,q1,q2
        if i==0: d=a1; ux,uy,uz=-a0*d,1-a1*d,-a2*d; r=(ux*ux+uy*uy+uz*uz)**.5; ux/=r; uy/=r; uz/=r
        else:
            c=t0*a0+t1*a1+t2*a2; b0,b1,b2=t1*a2-t2*a1,t2*a0-t0*a2,t0*a1-t1*a0; f=(b0*ux+b1*uy+b2*uz)/(1+c)      # carried along without turning
            ux,uy,uz=c*ux+b1*uz-b2*uy+f*b0,c*uy+b2*ux-b0*uz+f*b1,c*uz+b0*uy-b1*ux+f*b2
        if i==0: a=0.
        elif i<n-2: a=x[3*m+i-1]
        else:
            d=w1[0]*a0+w1[1]*a1+w1[2]*a2; v0,v1,v2=w1[0]-d*a0,w1[1]-d*a1,w1[2]-d*a2; a=np.arctan2((uy*v2-uz*v1)*a0+(uz*v0-ux*v2)*a1+(ux*v1-uy*v0)*a2,ux*v0+uy*v1+uz*v2)
        co,si=np.cos(a),np.sin(a); g0,g1,g2=a1*uz-a2*uy,a2*ux-a0*uz,a0*uy-a1*ux; m0,m1,m2=co*ux+si*g0,co*uy+si*g1,co*uz+si*g2; o0,o1,o2=a1*m2-a2*m1,a2*m0-a0*m2,a0*m1-a1*m0
        if i:
            w=2/(1+c); b0*=w; b1*=w; b2*=w; k1=.5*(b0*(m0+pk1x)+b1*(m1+pk1y)+b2*(m2+pk1z)); k2=.5*(b0*(o0+pk2x)+b1*(o1+pk2y)+b2*(o2+pk2z)); e+=.5*(E1*k1*k1+E2*k2*k2)/h+.5*GJ*(a-ap)**2/h
        t0,t1,t2=a0,a1,a2; ap=a; pk1x,pk1y,pk1z=m0,m1,m2; pk2x,pk2y,pk2z=o0,o1,o2
    return e
@nb.njit
def GR(x,fix,n,h,E1,E2,GJ,KS,w1):
    g=np.empty(len(x)); d=1e-5
    for i in range(len(x)): v=x[i]; x[i]=v+d; a=EN(x,fix,n,h,E1,E2,GJ,KS,w1); x[i]=v-d; b=EN(x,fix,n,h,E1,E2,GJ,KS,w1); x[i]=v; g[i]=(a-b)/(2*d)
    return g
@nb.njit
def HE(x,fix,n,h,E1,E2,GJ,KS,w1):
    m=len(x); H=np.empty((m,m)); d=2e-4
    for i in range(m): v=x[i]; x[i]=v+d; a=GR(x,fix,n,h,E1,E2,GJ,KS,w1); x[i]=v-d; b=GR(x,fix,n,h,E1,E2,GJ,KS,w1); x[i]=v; H[i]=(a-b)/(2*d)
    return (H+H.T)/2
def newton(x,ar):
    lam=1e-3; e=EN(x,*ar); H=None
    for it in range(60):
        g=GR(x.copy(),*ar)
        if np.abs(g).max()<2e-7: break
        H=HE(x.copy(),*ar); D=np.diag(np.abs(np.diag(H))+1e-6)
        while True:
            try: dx=np.linalg.solve(H+lam*D,-g)
            except Exception: lam*=10; continue
            e1=EN(x+dx,*ar)
            if e1<=e+1e-13: x=x+dx; e=e1; lam=max(lam/10,1e-9); break
            lam*=10
            if lam>1e8: return x
    return x
def curv(x,fix,n,h,w1):
    P=np.empty((n,3)); P[:2]=fix[:2]; P[-2:]=fix[2:]; P[2:-2]=x[:3*(n-4)].reshape(-1,3); T,l,U=frames(P); a=np.zeros(n-1); a[1:-1]=x[3*(n-4):]; t=T[-1]; w=w1-t*(w1@t); w/=np.linalg.norm(w); a[-1]=np.arctan2(np.cross(U[-1],w)@t,U[-1]@w); K=[]
    for i in range(1,n-1):
        kb=2*np.cross(T[i-1],T[i])/(1+T[i-1]@T[i]); k=np.zeros(2)
        for j in(i-1,i): c,s=np.cos(a[j]),np.sin(a[j]); m1=c*U[j]+s*np.cross(T[j],U[j]); k+=.5*np.array([kb@m1,kb@np.cross(T[j],m1)])
        K.append(np.r_[k,a[i]-a[i-1]]/h)
    return np.array(K)
def tilted(ri,ro,a0,a1,cases,E2,n=31,GJ=1.5,tip=0.):      # GJ: twisting against bending, 4G/E of a thin strip
    t=np.radians(np.linspace(a0,a1,n)); r=np.linspace(ri,ro,n); P=np.c_[r*np.cos(t),0*t,r*np.sin(t)]; h=np.linalg.norm(np.diff(P,axis=0),axis=1).mean(); base=None; out=[]
    sg=np.sign(a1-a0); e=t[-1]+sg*(np.pi/2+np.radians(tip)-h/2/r[-1]); P[-2]=P[-1]-h*np.array([np.cos(e),0,np.sin(e)]); e=t[0]+sg*(np.pi/2+h/2/r[0]); P[1]=P[0]+h*np.array([np.cos(e),0,np.sin(e)])
    for lab,*mv in cases:
        x=np.r_[P[2:-2].ravel(),np.zeros(n-3)] if base is None else x0.copy()
        for f in((1.,) if base is None else np.linspace(0,1,9)[1:]):      # in eight small steps, each from the last: in one stride the sum can jump to a shape turned over in itself
            tx,tz,dy,th=(f*v for v in mv); a,b,c=np.radians([tx,tz,th]); X=np.array([[1,0,0],[0,np.cos(a),-np.sin(a)],[0,np.sin(a),np.cos(a)]]); Z=np.array([[np.cos(b),-np.sin(b),0],[np.sin(b),np.cos(b),0],[0,0,1]]); Y=np.array([[np.cos(c),0,np.sin(c)],[0,1,0],[-np.sin(c),0,np.cos(c)]]); A=Y@X@Z
            fix=np.vstack([P[:2],P[-2:]@A.T+[0,dy,0]]); w1=A@np.array([0,1.,0]); ar=(fix,n,h,1.,E2,GJ,3000.,w1); x=newton(x,ar); g=float(np.abs(GR(x.copy(),*ar)).max())
        assert g<1e-4,f"{lab}: not at rest, {g:.1e}"
        K=curv(x,fix,n,h,w1); PP=x[:3*(n-4)].reshape(-1,3)
        if base is None: base,x0=K,x.copy(); continue
        assert np.degrees(np.abs(K[:,2]).max())<5,f"{lab}: the strip has turned over in itself"
        D=np.abs(K-base); out.append(dict(case=lab,edge_strain_percent=round(330*float(D[:,1].max()),4),flat_change_as_radius_mm=round(1/max(float(D[:,0].max()),1e-6)),twist_deg_per_mm=round(float(np.degrees(D[:,2].max())),2),sideways_mm=round(float(np.abs(PP[:,1]).max()),2)))
    return out

def strip(j,walk=False,n=80):
    """the strip in the plane, in every pose, the axis shifted or not. The sum is done with the angle rising; at the ankle the ribbon runs the other way, so everything is mirrored"""
    J=JOINT[j]; s=1 if J["end"]>J["start"] else -1; tu=abs(J["end"]-J["start"])/360; d=J["shift"]; ps=[(s*turn(j,p),dx,dz) for p in J["walking" if walk else "poses"] for dx,dz in((0,0),(d,0),(0,d),(-d,0),(0,-d))]; ri,ro=J["r"]
    return solve(ri-1.2,ro+1.2,tu,ps,n=n,tip=J['tip'])
def middle(j,n=80):
    """the ribbon's middle line in every pose of JOINT, in leg coordinates (x,z), from the drive's end to the frame's"""
    J=JOINT[j]; s=1 if J["end"]>J["start"] else -1; a0=np.radians(J["start"]); L,K,M=solve(J["r"][0]-1.2,J["r"][1]+1.2,abs(J["end"]-J["start"])/360,[(s*turn(j,p),0,0) for p in J["poses"]],n=n,tip=J["tip"]); out={}
    for p,m in zip(J["poses"],M):
        x,y=m[3].T; y=s*y; out[p]=np.c_[np.cos(a0)*x-np.sin(a0)*y,np.sin(a0)*x+np.cos(a0)*y]+np.array(J["axis"])
    return out
if __name__=="__main__":
    L,K,_=solve(50.,52.,.25,[(0,0,0)],n=80,gap=.6); k=np.abs(K).max()*51; assert abs(k-1)<.01,f"a quarter circle held in direction at both ends must stay a circle: {k:.3f}"
    out={}
    for j,J in JOINT.items():
        for walk in(True,False):
            L,K,M=strip(j,walk); D=float((K.max(0)-K.min(0)).max()); r=dict(free_length_mm=round(float(L),1),degrees_round=abs(J["end"]-J["start"]),tightest_bend_mm=round(1/float(np.abs(K).max()),1),change_as_radius_mm=round(1/D),strain_percent_copper_in_the_middle=round(100*HALF*D,4),strain_percent_copper_0_005_off=round(100*(HALF+OFF)*D,4),radii_mm=[round(min(m[0] for m in M),1),round(max(m[1] for m in M),1)],ends_missed_by_mm=round(max(m[2] for m in M),3)); out.setdefault(j,{})["walking" if walk else "whole travel"]=r; print(j,"walking" if walk else "whole travel",r,flush=True)
        out[j]["tilt"]=[]
        for E2,GJ in((400.,1.5),(1500.,1.5),(6000.,.75),(6000.,1.5)):
            for t in(0.,max((turn(j,p) for p in J["walking"]),key=abs)):
                for r in tilted(*J["r"],J["start"],J["end"],[("rest",0,0,0,0),*[(a,x,z,y,t) for a,x,z,y in TILT[j]]],E2,n=21,GJ=GJ,tip=J["tip"]):
                    r=dict(edge_over_flat_stiffness=E2,twist_over_flat=GJ,drive_turned=round(t,1),**r,stretch_by_twist_percent=round(50*(3.3*np.radians(r["twist_deg_per_mm"]))**2,4)); out[j]["tilt"].append(r); print(j,"frame's movement doubled,",r,flush=True)
    json.dump(dict(built=False,whole_travel_how_often="36,500 a year at the knee (sitting down 100 times a day), the same at the ankle (steep stairs, ramps): assumed; level steps 1.5 million a year: assumed",level_step="knee 0 to 62, ankle -20 to 10 degrees, after analysis/gait/gait.json; the foot's stop is at -20",life="none given: a bending test comes first; changed every year",source="https://ntrs.nasa.gov/citations/20210023847",**out),open(_h+"/loom_ring.json","w"),indent=1)
