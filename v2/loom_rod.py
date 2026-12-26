"""python v2/loom_rod.py [--check] [--step 2]     every cable that moves, as an elastic rod, through the whole travel: knee 0 to 120 degrees, ankle 20 down and 20 up.
A rod has a stiffness in bending and in twist, a weight and a fixed length. Its two ends are clamped to what carries them and move with it. It is pushed off every solid (distance field, LOOM_H mm) and off every other cable, those that move solved together with it. No path is prescribed: what is found is where forces balance.
Each travel is solved three times, with 0.3, 1 and 4 times the stiffness, because the stiffness is estimated and not measured.
Rule for bends: 3 x thickness for a lead that lies still (NASA-STD-8739.4A, table 7-1, https://nepp.nasa.gov/files/27631/NSTD87394A.pdf); 10 x for one that moves at every step: assumed, no maker's figure for wires this thin was opened.
--plate: the tails of the stages while the cooling plate stands 45 mm in front of the leg and goes home: is each long enough, and where does it lie then. A tail, its joint and the lead behind it are one rod; the joint's stiffness and thickness are left out.
--check compares the solver with exact solutions of a cantilever with a follower force: Batista 2013, https://arxiv.org/abs/1303.6490, table 5. Twist and contact are not covered by that comparison.
Assumed: strands of 0.08 mm, copper areas in CU, straight when free, leg upright, joint turned slowly, no friction. Nothing here has been built. Writes v2/loom_rod.json."""
import sys,os,json,time,re
_h=os.path.dirname(os.path.abspath(__file__)); sys.path.append(_h); import loom_route as W, numpy as np, numba as nb
from multiprocessing import get_context
CU={.6:.03,.8:.05,.9:.08,1.:.14,1.2:.14,1.4:.25,1.8:.5,2.:.75,2.5:1.}; SHEATH=3000.; KS,KC,KH=3000.,5.,50.       # mm2 of copper by outside diameter; N mm2, wound steel sheath, assumed; N per unit strain, N/mm per mm, N/mm
def stiff(c):
    d,n=c["wire"],c["n"]
    if c["id"]=="release_sheath": return SHEATH,np.pi/4*(9-1)*7.8e-6*9.81*.8
    a=CU[min(CU,key=lambda x:abs(x-d))]; return n*(a*117e3*.08**2/16+5*np.pi/64*(d**4-(a*1.6)**2))*(1.5 if c["id"]=="thigh" else 1),n*(a*8.96e-6+(np.pi*d*d/4-a*1.25)*1.3e-6)*9.81
@nb.njit(cache=True)
def twist(Q,m0,m1):
    """angle from the start's mark, carried along the curve without turning, to the end's mark; with its gradient"""
    n=len(Q); G=np.zeros((n,3)); u=m0.copy(); T=np.zeros((n-1,3)); l=np.zeros(n-1)
    for i in range(n-1): v=Q[i+1]-Q[i]; l[i]=np.sqrt((v*v).sum()); T[i]=v/l[i]
    u=u-T[0]*(u*T[0]).sum(); u/=np.sqrt((u*u).sum())
    for i in range(1,n-1):
        a,b=T[i-1],T[i]; c=np.cross(a,b); q=1+(a*b).sum(); u=u+np.cross(c,u)+np.cross(c,np.cross(c,u))/q; kb=2*c/q
        G[i-1]-=kb/(2*l[i-1]); G[i+1]+=kb/(2*l[i]); G[i]+=kb/(2*l[i-1])-kb/(2*l[i])
    w=m1-T[-1]*(m1*T[-1]).sum(); s=(np.cross(u,w)*T[-1]).sum(); return np.arctan2(s,(u*w).sum()),G
@nb.njit(cache=True,fastmath=True)
def near_line(p,O):
    """nearest point of the chain O to p"""
    best=1e18; q=np.zeros(3); at=0; x,y,z=p[0],p[1],p[2]
    for j in range(len(O)-1):
        a,b,c=O[j,0],O[j,1],O[j,2]; e,f,g=O[j+1,0]-a,O[j+1,1]-b,O[j+1,2]-c; t=((x-a)*e+(y-b)*f+(z-c)*g)/(e*e+f*f+g*g+1e-12); t=min(max(t,0.),1.); a+=e*t; b+=f*t; c+=g*t; d=(a-x)**2+(b-y)**2+(c-z)**2
        if d<best: best=d; q[0]=a; q[1]=b; q[2]=c; at=j
    return np.sqrt(best),q,at
@nb.njit(cache=True)
def build(Q,h,EI,GJ,L,phi0,m0,m1,wt,fend,r,free,Ds,los,Rm,cm,gh,hi,hp,OQ,on,need,full):
    """energy, forces and a positive stiffness matrix"""
    n=len(Q); N=3*n; g=np.zeros(N); e=0.; K=np.zeros((N,N)) if full else np.zeros((1,1)); d=np.zeros(3)
    for i in range(n-1):
        v=Q[i+1]-Q[i]; l=np.sqrt((v*v).sum()); t=v/l; s=l/h-1; e+=.5*KS*h*s*s
        for a in range(3):
            f=KS*s*t[a]; g[3*i+3+a]+=f; g[3*i+a]-=f
            if full:
                for b in range(3):
                    k=KS/h*t[a]*t[b]+max(KS*s,0.)/l*((a==b)-t[a]*t[b]); K[3*i+a,3*i+b]+=k; K[3*i+3+a,3*i+3+b]+=k; K[3*i+a,3*i+3+b]-=k; K[3*i+3+a,3*i+b]-=k
    c=EI/h**3; w=(1.,-2.,1.)
    for i in range(1,n-1):
        for a in range(3):
            x=Q[i-1,a]-2*Q[i,a]+Q[i+1,a]; e+=.5*c*x*x
            for j in range(3):
                g[3*(i-1+j)+a]+=c*x*w[j]
                if full:
                    for m in range(3): K[3*(i-1+j)+a,3*(i-1+m)+a]+=c*w[j]*w[m]
    if GJ>0:
        p,G=twist(Q,m0,m1); p-=phi0; p-=2*np.pi*np.round(p/(2*np.pi)); e+=.5*GJ/L*p*p; G=G.ravel(); g+=GJ/L*p*G
        if full:
            for i in range(N):
                if G[i]!=0.:
                    for j in range(N): K[i,j]+=GJ/L*G[i]*G[j]
    for i in range(n): e+=wt*h*Q[i,2]; g[3*i+2]+=wt*h
    for a in range(3): e-=fend[a]*Q[-1,a]; g[N-3+a]-=fend[a]
    for i in range(n):
        if not free[i]: continue
        for t in range(len(Ds)):
            M=Rm[t]; x=Q[i]-cm[t]; v=W._near(Ds[t],los[t],gh,x[0]*M[0,0]+x[1]*M[1,0]+x[2]*M[2,0],x[0]*M[0,1]+x[1]*M[1,1]+x[2]*M[2,1],x[0]*M[0,2]+x[1]*M[1,2]+x[2]*M[2,2],d); o=r-v
            if o>0:
                k=KC*h; e+=.5*k*o*o; u=np.array([M[a,0]*d[0]+M[a,1]*d[1]+M[a,2]*d[2] for a in range(3)])
                for a in range(3):
                    g[3*i+a]-=k*o*u[a]
                    if full:
                        for b in range(3): K[3*i+a,3*i+b]+=k*u[a]*u[b]
    for t in range(len(on)-1):
        O=OQ[on[t]:on[t+1]]
        for i in range(2,n-2):
            v,z,_=near_line(Q[i],O); o=need[t,i]-v
            if o>0 and v>1e-6:
                k=KC*h; e+=.5*k*o*o; u=(Q[i]-z)/v
                for a in range(3):
                    g[3*i+a]-=k*o*u[a]
                    if full:
                        for b in range(3): K[3*i+a,3*i+b]+=k*u[a]*u[b]
    for t in range(len(hi)):
        for a in range(3):
            x=Q[hi[t],a]-hp[t,a]; e+=.5*KH*x*x; g[3*hi[t]+a]+=KH*x
            if full: K[3*hi[t]+a,3*hi[t]+a]+=KH
    return e,g,K
NOF=np.zeros(3)
def balance(Q,mv,args,it=60,tol=2e-4):
    """Newton's steps, damped, none longer than 0.6 mm. Gives the shape and the largest force left over, N"""
    mu=1e-3; e,g,K=build(Q,*args,True); ix=np.flatnonzero(np.repeat(mv,3))
    for _ in range(it):
        if np.abs(g[ix]).max()<tol: break
        while True:
            A=K[np.ix_(ix,ix)]; A[np.diag_indices(len(ix))]+=mu; s=np.zeros(len(g)); s[ix]=-np.linalg.solve(A,g[ix]); m=np.abs(s).max(); s*=min(1,.6/m); q=Q+s.reshape(-1,3); e1,_,_=build(q,*args,False)
            if e1<=e+1e-10 or mu>1e5: break
            mu*=6
        if mu>1e5: break
        Q=q; mu=max(mu/4,1e-6); e,g,K=build(Q,*args,True)
        if m<1e-5: break
    return Q,float(np.abs(g[ix]).max())
def cantilever():
    """a follower force across the tip: lam2 = F L2/EI -> tip angle, x/L, y/L, exact values as printed in table 5. The force's direction is found by secant steps: it must stand square to the tip"""
    out=[]
    for lam,ang,x,y in((2.,55.48,.7674,.5738),(13.75,180.,0.,.4570)):
        for n in(41,81):
            L=100.; h=L/(n-1); EI=30.; Q=np.zeros((n,3)); Q[:,0]=np.linspace(0,L,n)-h/2; mv=np.ones(n,bool); mv[:2]=False; L_=L-h/2; B=0.; E=(np.zeros((0,1,1,1),"f4"),np.zeros((0,3)),np.zeros((0,3,3)),np.zeros((0,3)),.8,np.zeros(0,int),np.zeros((0,3)),np.zeros((0,3)),np.zeros(1,int),np.zeros((0,n)))
            def tip(q): e=np.diff(q,axis=0); a=np.unwrap(np.arctan2(e[:,2],e[:,0])); return a[-1]
            def bent(F,B): nonlocal Q; Q,_=balance(Q,mv,(h,EI,0.,L,0.,NOF,NOF,0.,F*np.array([-np.sin(B),0,np.cos(B)]),1.,np.zeros(n,bool),*E),it=200,tol=1e-9); return tip(Q)-B
            for F in np.linspace(0,lam*EI/L_**2,int(lam*3)+2)[1:]:
                B0,f0=B,bent(F,B); B1=B0+max(f0,-1)*.7+1e-4
                for _ in range(40):
                    f1=bent(F,B1)
                    if abs(f1)<1e-7 or f1==f0: break
                    B0,f0,B1=B1,f1,B1-np.clip(f1*(B1-B0)/(f1-f0),-.3,.3)
                B=B1
            out.append(dict(load=lam,nodes=n,angle=round(float(np.degrees(tip(Q))),2),angle_exact=ang,x=round(float(Q[-1,0]/L_),4),x_exact=x,y=round(float(Q[-1,2]/L_),4),y_exact=y,square_to_tip_within_deg=float(np.degrees(abs(f1))))); print(out[-1],flush=True)
    return out
def twisted():
    """a straight rod, both ends clamped, one end turned: it leaves the straight line when the torque reaches x EI/L (L between the middles of the clamped pieces), x/2 the first root of tan(x/2) = x/2, that is 8.987. Exact for slender rods (follows from EI w'' = torque x w' with w = w' = 0 at both ends). Found here from the solver's own forces: the smallest stiffness of the straight rod passes zero"""
    from scipy.optimize import brentq; ex=2*brentq(lambda x:np.tan(x)-x,4.4,4.4999); out=[]
    for n in(21,41,81):
        L,EI,GJ=100.,30.,150.; h=L/(n-1); Q=np.zeros((n,3)); Q[:,0]=np.arange(n)*h; E=(np.zeros((0,1,1,1),"f4"),np.zeros((0,3)),np.zeros((0,3,3)),np.zeros((0,3)),.8,np.zeros(0,int),np.zeros((0,3)),np.zeros((0,3)),np.zeros(1,int),np.zeros((0,n))); ix=np.arange(6,3*n-6); m0=np.array([0.,1,0])
        def low(x):
            f=x*EI/GJ; m1=np.array([0.,np.cos(f),np.sin(f)]); K=np.zeros((len(ix),)*2)
            for c,i in enumerate(ix):
                g=[]
                for d in(1e-4,-1e-4): q=Q.copy(); q.ravel()[i]+=d; g.append(build(q,h,EI,GJ,L,0.,m0,m1,0.,NOF,1.,np.zeros(n,bool),*E,False)[1][ix])
                K[c]=(g[0]-g[1])/2e-4
            return float(np.linalg.eigvalsh((K+K.T)/2)[0])
        x=brentq(low,6,11,xtol=1e-3); out.append(dict(case="twist",nodes=n,torque=round(x*(L-h)/L,3),torque_exact=round(ex,3))); print(out[-1],flush=True)
    return out
def pressed():
    """a rod clamped flat on top of a cylinder, its far end pulled across by a force P that keeps its direction. Exact: it lies on the cylinder up to s, where P's moment has fallen to EI/R, and is free beyond (no friction). The free part is integrated to 1e-10. The cylinder is given to the solver as a distance grid, like the leg's solids"""
    from scipy.integrate import solve_ivp; from scipy.optimize import brentq; out=[]; EI,L,R,r=30.,60.,20.,1.
    for P in(.06,.12):
        def end(s,full=False):
            z=solve_ivp(lambda t,y:[y[1],-P/EI*np.cos(y[0]),np.cos(y[0]),-np.sin(y[0])],(s,L),[s/R,1/R,R*np.sin(s/R),R*np.cos(s/R)],rtol=1e-11,atol=1e-11); return z.y[:,-1] if full else z.y[1,-1]
        g=np.linspace(0,min(L,R*1.55),200); v=[end(x) for x in g]; i=next(i for i in range(199) if v[i]*v[i+1]<=0); s=brentq(end,g[i],g[i+1]); t=end(s,True)
        for H_,n in((.8,49),(.4,49),(.4,97)):
            h=L/(n-1); lo=np.array([-30.,-4.,-30.]); N=(np.array([110,8,70])/H_).astype(int); x,y,z=[lo[k]+H_*np.arange(N[k]) for k in range(3)]; D=(np.sqrt(x[:,None,None]**2+z[None,None,:]**2)+0*y[None,:,None]-(R-r)).astype("f4")
            Q=np.zeros((n,3)); Q[:,0]=np.arange(n)*h-h/2; Q[:,2]=R; mv=np.ones(n,bool); mv[:2]=False; L_=L; Q[0,2]=Q[1,2]=R; free=np.ones(n,bool)
            q=np.zeros((n+1,3)); q[:,0]=np.arange(n+1)*h-h/2; q[:,2]=R; Lc=L; h_=L/(n-.5); q=np.zeros((n+1,3)); q[:,0]=np.arange(n+1)*h_-h_/2; q[:,2]=R; mv=np.ones(n+1,bool); mv[:2]=False
            for f in np.linspace(0,P,15)[1:]: q,res=balance(q,mv,(h_,EI,0.,L,0.,NOF,NOF,0.,np.array([0,0,-f]),r,mv,nb.typed.List([D]),nb.typed.List([lo]),np.eye(3)[None],np.zeros((1,3)),H_,np.zeros(0,int),np.zeros((0,3)),np.zeros((0,3)),np.zeros(1,int),np.zeros((0,n+1))),it=200,tol=1e-6)
            d=np.hypot(q[:,0],q[:,2])-R; on=np.flatnonzero(d<1e-3); push=KC*h_*np.maximum(0,-d).sum(); e=np.diff(q[-2:],axis=0)[0]
            out.append(dict(case="contact",force=P,grid=H_,nodes=n,tip_x=round(float(q[-1,0]),2),tip_x_exact=round(float(t[2]),2),tip_z=round(float(q[-1,2]),2),tip_z_exact=round(float(t[3]),2),lies_on_to_mm=round(float((on.max()-.5)*h_),1),lies_on_exact=round(float(s),1),push_N=round(float(push),4),push_exact=round(float(P*np.cos(s/R)),4),left_N=float(res))); print(out[-1],flush=True)
    return out
def near_part(o,lo,hi):
    """the stretch of a chain that comes into the box"""
    k=np.flatnonzero(((o>lo)&(o<hi)).all(1)); return o[max(0,k[0]-1):k[-1]+2] if len(k) else o[:0]
def there(step):
    """the parts that are in the leg when `step` comes, read from the assembly order: what arrives later cannot be in the way"""
    o=_h+"/../order/"; S={}; by={}; got=set()
    for f in sorted(os.listdir(o)):
        if f.endswith(".json") and not f.startswith("main"):
            J=json.load(open(o+f)); [S.__setitem__(q["id"],q) for q in (J.get("steps") or [] if isinstance(J,dict) else []) if isinstance(q,dict) and "add" in q and "id" in q]
    for q in S.values(): by.setdefault(q["bench"],[]).append(q)
    def add(a):
        for q in a: [add(t["add"]) for t in by.get(q[6:],[])] if q.startswith("bench:") else got.add(re.sub(r"\[.*","",q))
    ids=re.findall(r'"([a-z]+\.[0-9a-z]+)"',open(o+("main.json" if os.path.exists(o+"main.json") else "main.draft.json")).read()); assert step in ids,step
    for q in ids[:ids.index(step)]:
        if q in S and S[q]["bench"]=="leg": add(S[q]["add"])
    return got
def tubes(C): return [c for c in C if c["moves"][0]!=c["moves"][1]]
EDGE=((24.,-33.,0.),(24.,33.,0.),(24.,0.,166.),(24.,0.,276.))      # hinge lines right, left, bottom, top: the plate's own edges, on its front face
PLATE=re.compile(r"n1_|plate|stage_|big_solder"); JOINED=[(f"knee_lead_{i}",f"knee_phase_{i}") for i in(1,2,3)]+[("knee_enc","knee_sens")]+[(f"pack_{q}",f"{s}_power_{q}") for s in("knee","ankle") for q in("plus","minus")]
def plate_cables(C):
    """what hangs between leg and plate, each tail as one rod with its joint and the lead behind it"""
    D={c["id"]:c for c in C}; out=[c for c in C if c["id"] not in {i for q in JOINED for i in q} and not re.match("ankle_phase|ankle_enc|ankle_winding|knee_winding|knee_can|ankle_can",c["id"])]; add=[]
    for a,b in JOINED:
        a,b=D[a],D[b]; A,B=np.array(a["path"]),np.array(b["path"]); add.append(dict(a,id=a["id"]+"+"+b["id"],path=np.vstack([A,A[-1]+(B[0]-A[-1])*np.linspace(.1,.9,9)[:,None],B]).tolist(),moves=[a["moves"][0],"plate"],held=[],wire=min(a["wire"],b["wire"]),thick=min(a["thick"],b["thick"])))
    return out+add+[dict(D[i],moves=[D[i]["moves"][0],"plate"]) for i in D if re.match("ankle_phase|ankle_enc|ankle_winding|knee_can|ankle_can",i)]
def run(job):
    nm,fac,step=job; from threadpoolctl import threadpool_limits; threadpool_limits(1); C=CABLES; B=[]; u=lambda v:v/np.linalg.norm(v); hit={"plate"} if nm=="plate" else {"thigh","kbody","krod"} if nm=="knee" else {"foot","abody","arod"}
    for c in tubes(C):
        if not set(c["moves"])&hit: continue
        P=np.array(c["path"]); L=W.length(P); n=max(9,int(round(L/1.25))+1); Q=W.resample(P,n); h=L/(n-1); s=np.arange(n)*h; s=np.minimum(s,L-s); EI,wt=stiff(c); mv=np.ones(n,bool); mv[[0,1,-2,-1]]=False; hold=[int(np.linalg.norm(Q-np.array(q),axis=1).argmin()) for q in c.get("held",[])]
        ref=np.array([0.,1,0]); ref=ref if abs(u(Q[1]-Q[0])@ref)<.8 else np.array([1.,0,0]); re=np.array([0.,1,0]); re=re if abs(u(Q[-1]-Q[-2])@re)<.8 else np.array([1.,0,0])
        B.append(dict(c=c,id=c["id"],Q=Q,P=Q.copy(),h=h,L=L,s=s,EI=EI*fac,wt=wt,mv=mv,hold=np.array(hold,int),r=c["thick"]/2,m0=ref,m1=re,phi0=twist(Q,ref,re)[0],free=s>6,out=[]))
    ids={b["id"] for b in B}; still=[(c["id"],np.array(c["path"]),c["thick"]/2,set(c["moves"])) for c in C if c["id"] not in ids]
    for b in B:      # near the plugs cables may lie as close as they are drawn, elsewhere no closer than their thickness
        b["o"]=[(i,None,None) for i in ids if i!=b["id"]]+[(i,p,r) for i,p,r,_ in still]; b["need"]=[]
        for i,p,r in b["o"]:
            if p is None: x=next(x for x in B if x["id"]==i); p,r=x["P"],x["r"]
            z=np.array([near_line(q,p)[0] for q in b["P"]]); b["need"].append(np.where(b["s"]<b["c"]["loose"]+4,np.minimum(z,b["r"]+r),b["r"]+r))
        b["need"]=np.array(b["need"])
        if nm=="plate": b["need"]=np.minimum(b["need"],np.array([[near_line(q,next(x["P"] for x in B if x["id"]==i) if p is None else p)[0] for q in b["P"]] for i,p,_ in b["o"]]))
    poses=[(float(k),0.) for k in np.arange(0,45.01,1.5)] if nm=="plate" else [(float(k),0.) for k in[*np.arange(0,112.01,step),113.]] if nm=="knee" else [(0.,(1 if nm=="ankle_up" else -1)*float(a)) for a in np.arange(0,20.01,step/2)]
    GN=list(FIELD.g); poses=poses+poses[-2::-1]; gone=len(poses)//2      # out and back
    for ip,p in enumerate(poses):
        fr=[W.motion(g,p) for g in GN]; Rm=np.array([f[0] for f in fr]); cm=np.array([f[1] for f in fr])
        for b in B:
            ga,gb=b["c"]["moves"]; a=W.moved(ga,p,b["P"][:2]); z=W.moved(gb,p,b["P"][-2:]); t=np.linspace(0,1,len(b["Q"]))[:,None]
            Q=b["Q"]+(1-t)*(a[0]-b["Q"][0])+t*(z[1]-b["Q"][-1]); Q[:2]=a; Q[-2:]=z; b["Q"]=Q; b["m"]=(W.motion(ga,p)[0]@b["m0"],W.motion(gb,p)[0]@b["m1"])
        for sw in range(40 if ip==0 else 15):
            mx=0.
            for b in B:
                O=[next(x["Q"] for x in B if x["id"]==i) if q is None else q for i,q,_ in b["o"]]; lo,hi=b["Q"].min(0)-9,b["Q"].max(0)+9; O=[near_part(o,lo,hi) for o in O]; ke=[t for t,o in enumerate(O) if len(o)]; O=[O[t] for t in ke] or [np.full((2,3),1e4)]; on=np.r_[0,np.cumsum([len(o) for o in O])]; need=b["need"][ke] if ke else np.zeros((1,len(b["Q"])))
                Q,res=balance(b["Q"],b["mv"],(b["h"],b["EI"],.75*b["EI"],b["L"],b["phi0"],*b["m"],b["wt"],NOF,b["r"],b["free"],DD,LOS,Rm,cm,W.H,b["hold"],b["P"][b["hold"]],np.concatenate(O),on,need)); mx=max(mx,np.abs(Q-b["Q"]).max()); b["Q"]=Q; b["res"]=res
            if mx<.03: break
        for b in B:
            Q=b["Q"]; k=np.linalg.norm(Q[:-2]-2*Q[1:-1]+Q[2:],axis=1)/b["h"]**2; rad=1/np.maximum(k,1e-6); s=b["s"][1:-1]; mid=np.where(s>b["c"]["loose"],rad,9e9); d,_,who=FIELD.dist(Q,p); d=np.where(b["free"],d-b["r"],9e9); j=int(d.argmin()); i=int(rad.argmin())+1; im=int(mid.argmin())+1
            dc=[]
            for t,(o,q,_) in enumerate(b["o"]):
                q=next(x["Q"] for x in B if x["id"]==o) if q is None else q; v=np.array([near_line(x,q)[0] for x in Q])-b["need"][t]; v[:2]=v[-2:]=9; dc.append((float(v.min()),o,Q[int(v.argmin())].round(1).tolist()))
            dc=min(dc) if dc else (9.,"",[]); ten=float((np.linalg.norm(np.diff(Q,axis=0),axis=1)/b["h"]-1).max()*KS); tw=twist(Q,*b["m"])[0]-b["phi0"]; tw-=2*np.pi*round(tw/2/np.pi)
            b["out"].append(dict(pose=p[0] or p[1],back=ip>gone,rmin=float(rad.min()),rmin_at=Q[i].round(1).tolist(),rmid=float(mid.min()),rmid_at=Q[im].round(1).tolist(),gap=float(d[j]),gap_at=Q[j].round(1).tolist(),gap_to=str(who[j]),cable_gap=dc[0],cable=dc[1],cable_at=dc[2],push=float(KC*max(0,-d[j])*b["h"]),pull=ten,twist=float(np.degrees(tw)),left=b["res"],moved=float(np.linalg.norm(Q-b["P"],axis=1).max()) if ip==0 else 0,x=float(Q[:,0].min()),path=Q.round(2).tolist()))
    return [dict(cable=b["id"],move=nm,stiffness=fac,EI=round(b["EI"],1),length=round(b["L"],1),thick=round(2*b["r"],2),wire=b["c"]["wire"],n=b["c"]["n"],poses=b["out"]) for b in B]
if __name__=="__main__":
    t0=time.time(); res={}
    if "--check" in sys.argv: C=sys.argv[sys.argv.index("--check")+1:]; res["check"]=[q for f in(twisted,pressed,cantilever) if not C or f.__name__ in C for q in f()]; C or json.dump(res["check"],open(_h+"/loom_rod_check.json","w"),indent=1); sys.exit()
    import loom_field_check as X; X.must()
    step=float(sys.argv[sys.argv.index("--step")+1]) if "--step" in sys.argv else 2.
    CABLES=json.load(open(_h+"/loom_ways.json"))["cables"]; PL_="--plate" in sys.argv; HERE_=there("loom.2360") if PL_ else None; DROP=lambda m,i:i=="air_wall_foam" or (PL_ and f"{m}/{i}" not in HERE_); FIELD=W.Field(skip=("loom",),drop=DROP,regroup=lambda m,p:"plate" if PL_ and m=="boards" and PLATE.match(p["id"]) else p["group"]); print("field",round(time.time()-t0),"s",flush=True)
    DD=nb.typed.List([v[0] for v in FIELD.g.values()]); LOS=nb.typed.List([np.asarray(v[1],float) for v in FIELD.g.values()])
    if PL_:
        CABLES=plate_cables(CABLES); HG=sys.argv[sys.argv.index("--hinge")+1] if "--hinge" in sys.argv else ""
        def slide(g,p):
            """the plate's way home: straight from the front, or, with --hinge, turned about one of its edges like a book, two degrees for each step of the pose, 90 at most"""
            if g!="plate": return np.eye(3),np.zeros(3)
            if not HG: return np.eye(3),np.array([p[0],0.,0.])
            c,s=np.cos(np.radians(2*p[0])),np.sin(np.radians(2*p[0])); R,a={"right":([[c,s,0],[-s,c,0],[0,0,1]],EDGE[0]),"left":([[c,-s,0],[s,c,0],[0,0,1]],EDGE[1]),"bottom":([[c,0,s],[0,1,0],[-s,0,c]],EDGE[2]),"top":([[c,0,-s],[0,1,0],[s,0,c]],EDGE[3])}[HG]; R=np.array(R); a=np.array(a,float); return R,a-R@a
        W.motion=slide
    jobs=[("plate",f,step) for f in((1.,) if HG else (1.,.3,4.))] if PL_ else [(m,f,step) for m in("knee","ankle_down","ankle_up") for f in(1.,.3,4.)]
    if "--one" in sys.argv: R=run(jobs[int(sys.argv[sys.argv.index("--one")+1])])
    else:
        with get_context("fork").Pool(min(9,len(jobs))) as pool: R=[x for r in pool.imap(run,jobs) for x in r]
    bad=0; T=[]; SO=X.Solids(skip=("loom",),drop=DROP,regroup=lambda m,p:"plate" if PL_ and m=="boards" and PLATE.match(p["id"]) else p["group"])
    def worst(r):
        """the five poses with the least room by the grid, measured once more on the solids; near the plugs nothing counts, as in the solve"""
        out=[]
        for v in sorted(r["poses"][:len(r["poses"])//2+1],key=lambda v:v["gap"])[:5]:
            Q=np.array(v["path"]); h=np.linalg.norm(np.diff(Q,axis=0),axis=1).mean(); s=np.arange(len(Q))*h; s=np.minimum(s,s[-1]-s); po=(v["pose"],0.) if r["move"] in("knee","plate") else (0.,v["pose"]); d=FIELD.dist(Q,po)[0]; k=np.flatnonzero(s>6); k=k[np.argsort(d[k])[:6]]; g=min((*SO.gap(Q[i],po),int(i)) for i in k); out.append(dict(pose=v["pose"],grid=round(v["gap"],2),solids=round(g[0]-r["thick"]/2,2),to=g[1],at=Q[g[2]].round(1).tolist()))
        return out
    for r in R:
        # laid once: three. Moved at every step: ten wire thicknesses, assumed, as no maker's figure for so thin a wire was found; the wires of a bundle lie loose, so the wire counts, not the bundle
        q=r["poses"]; one=r["n"]==1; f=lambda k,g=min:g(q,key=lambda v:v[k]); a,b,c,d=f("rmin"),f("rmid"),f("gap"),f("cable_gap"); K_=3 if r["move"]=="plate" else 10; ne=K_*r["wire"]; nm=K_*r["wire"] if r["move"]!="plate" or one else K_*r["thick"]; far=max(np.linalg.norm(np.array(x["path"])-np.array(y["path"]),axis=1).max() for x,y in zip(q[:len(q)//2],q[::-1]))
        w=dict(cable=r["cable"],move=r["move"],stiffness=r["stiffness"],EI=r["EI"],length=r["length"],bend=round(a["rmin"],1),bend_needs=round(ne,1),bend_at=[a["pose"],*a["rmin_at"]],bundle=round(b["rmid"],1),bundle_needs=round(nm,1),bundle_at=[b["pose"],*b["rmid_at"]],gap=round(c["gap"],2),gap_at=[c["pose"],c["gap_to"],*c["gap_at"]],cable_gap=round(d["cable_gap"],2),cable_at=[d["pose"],d["cable"],*d["cable_at"]],push_N=round(f("push",max)["push"],2),pull_N=round(f("pull",max)["pull"],2),twist=round(max(abs(v["twist"]) for v in q)),left_N=round(f("left",max)["left"],4),rest_moved=round(q[0]["moved"],1),out_back=round(float(far),1))
        w["worst_five"]=worst(r); e_=min(q["solids"] for q in w["worst_five"]); w["room_mm"]=e_; w["room"]="free" if min(e_,w["gap"])>X.ERR()+X.TOL else "touches or may touch" if e_>-.15 else "in the solid"
        w["ok"]=bool(e_>-.15 and w["bend"]>=ne and (one or w["bundle"]>=nm) and w["gap"]>-.15 and w["cable_gap"]>-.15 and w["pull_N"]<2); bad+=not w["ok"]; T.append(w); print("ok  " if w["ok"] else "FAIL",*[f"{k}={v}" for k,v in w.items() if k not in("ok","worst_five")],flush=True)
    o_="loom_rod_plate"+("_"+HG if HG else "") if PL_ else "loom_rod"; json.dump(T,open(_h+f"/{o_}.json","w"),indent=1); json.dump(R,open(_h+f"/{o_}_paths.json","w")); print(len(T),"cases,",bad,"fail,",round(time.time()-t0),"s"); sys.exit(bad>0)
