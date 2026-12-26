"""python v2/loom_roll.py [y ri ro S T0 lead]     the flat cable of the thigh where it crosses the knee: four wires side by side, so that it bends in one plane only.
One end is clipped to the left frame (radius ri about the knee axis, angle S from the front over the top), the other to the knee's head (radius ro, angle T0 plus the knee's bend). Between them hangs one U that rolls to and fro.
Solved as an elastic line of fixed length in that plane: no path is prescribed. Out from 0 to 113 degrees and back, distances to every solid at both edges of the ribbon. Not in it: weight, friction, the sideways give of the ribbon.
All sizes are assumed; nothing here has been built. Writes v2/loom_roll.json (the shapes at each angle, used by v2/loom.py and order/loom.json); a trial with other numbers writes nothing unless the word keep follows them."""
import sys,os,json; os.environ.setdefault("OMP_NUM_THREADS","1"); import numpy as np; from scipy.optimize import minimize
_h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,_h); r=np.radians; D,PITCH=.8,.85; HALF=1.5*PITCH+D/2
def start(ri,ro,S,T0,U0):
    R=(ro-ri)/2; a=np.linspace(S,U0,26); c=np.linspace(U0,T0,26); t=np.linspace(0,np.pi,14)[1:-1]; q=lambda R_,w:np.c_[R_*np.cos(r(w)),R_*np.sin(r(w))]; e=np.array([np.cos(r(U0)),np.sin(r(U0))]); n=np.array([e[1],-e[0]])
    return np.r_[q(ri,a),e*((ri+ro)/2)-np.cos(t)[:,None]*e*R+np.sin(t)[:,None]*n*R,q(ro,c)]
def solve(y,ri,ro,S,T0,lead,ts=0.,tt=0.,n=61):      # ts, tt: how far the two clips are turned out of the circle, degrees
    q=start(ri,ro,S,T0,T0-lead); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]; L=s[-1]; P=np.c_[[np.interp(np.linspace(0,L,n),s,q[:,k]) for k in(0,1)]].T; h=L/(n-1)
    def ends(th): a,b=r(S),r(T0+th); A,B=ri*np.array([np.cos(a),np.sin(a)]),ro*np.array([np.cos(b),np.sin(b)]); a+=r(ts); b+=r(tt); return A,A+h*np.array([np.sin(a),-np.cos(a)]),B-h*np.array([-np.sin(b),np.cos(b)]),B
    def E(x,e):
        P=np.empty((n,2)); P[0],P[1],P[-2],P[-1]=e; P[2:-2]=x.reshape(-1,2); d=np.diff(P,axis=0); l=np.linalg.norm(d,axis=1); K=100.; k=P[:-2]-2*P[1:-1]+P[2:]; g=np.zeros((n,2)); c=k/h**3; g[:-2]+=c; g[1:-1]-=2*c; g[2:]+=c; t=(K*(l-h)/h/l)[:,None]*d; g[:-1]-=t; g[1:]+=t
        return .5*(k**2).sum()/h**3+.5*K*((l-h)**2).sum()/h,g[2:-2].ravel()
    out=[]
    for th in[*range(0,113,4),113,*range(112,-1,-4)]:      # the knee stops at 112 degrees, one more for the give of the stop
        e=ends(float(th)); x=minimize(E,P[2:-2].ravel(),args=(e,),jac=True,method="L-BFGS-B",options=dict(maxiter=20000,maxfun=30000,ftol=1e-13,gtol=1e-7)).x; P=np.vstack([e[0],e[1],x.reshape(-1,2),e[2],e[3]]); out.append((th,P.copy()))
    return L,h,out
if __name__=="__main__":
    import loom_route as W
    p=[float(v) for v in sys.argv[1:9] if v!="keep"] or [39.,42.,55.,165.,100.,8.]; L,h,out=solve(*p); y=p[0]; F=W.Field(skip=("loom",)); half=len(out)//2; T=[]
    for i,(th,P) in enumerate(out):
        k=np.linalg.norm(P[:-2]-2*P[1:-1]+P[2:],axis=1)/h**2; c=(9.,"",[])
        for dy in(-HALF+D/2,HALF-D/2):
            V=np.c_[P[:,0],np.full(len(P),y+dy),P[:,1]+500]; d,_,g=F.dist(V,(float(th),0.)); j=d[3:-3].argmin()+3; c=min(c,(float(d[j])-D/2,str(g[j]),V[j].round(1).tolist()))
        T.append(dict(knee=th,back=i>half,bend=round(1/k.max(),2),clear=round(c[0],2),to=c[1],at=c[2],out_back=round(float(np.linalg.norm(P-out[-1-i][1],axis=1).max()),2),far=round(float(np.hypot(*P.T).max()),1)))
        if i<=half and (th%20==0 or th==113): print(T[-1])
    print("smallest bend",min(t["bend"] for t in T),"needs",6*D,"| least room",min(t["clear"] for t in T),"| out and back differ by at most",max(t["out_back"] for t in T),"mm | furthest from the knee axis",max(t["far"] for t in T),"| length",round(L,1))
    if len(sys.argv)<2 or sys.argv[-1]=="keep": json.dump(dict(y=p[0],ri=p[1],ro=p[2],S=p[3],T0=p[4],lead=p[5],tilt=(p+[0.,0.])[6:8],length=round(L,2),wire=D,pitch=PITCH,poses=T,paths={str(th):np.c_[P[:,0],np.full(len(P),p[0]),P[:,1]+500].round(3).tolist() for th,P in out[:half+1]}),open(_h+"/loom_roll.json","w"))
