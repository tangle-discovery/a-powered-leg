"""python v2/loom_wait.py [name ..]     where the plugs of the main board and of the knee node wait, tied back, while their board comes in from the front.
For each plug many places and turns are tried. One counts if the plug is clear of everything that is in the leg at that moment and of the space the board sweeps, if it hangs below the board and can come straight forward from there with the board in place, and if its own wires, as an elastic rod of their real length (v2/loom_rod.py), reach it without a bend tighter than 3 x one wire and without going through a solid. The place with the widest bend is kept.
Swept by the main board: x over 5, z 249.5 to 283. By the knee node: x over 8.2, z 437 to 468. NOT looked at: the boards' tray, which today reaches down to z 169 and is being redrawn; cables that wait beside each other are kept 0.5 mm apart as drawn. A strip of tape holds each plug to its own cable or to the frame: not drawn.
Nothing here has been built. Writes v2/loom_wait.json: pivot, axis, deg and offset of each plug in the form order/prove.py reads, and the way of the wire."""
import sys,os,json,time
_h=os.path.dirname(os.path.abspath(__file__)); sys.path.append(_h); import loom_rod as R,loom_route as W,numpy as np,numba as nb
C={c["id"]:c for c in json.load(open(_h+"/loom_ways.json"))["cables"]}; PT={p["name"]:p for p in json.load(open(_h+"/ports-boards.json"))["ports"]}; LM={p["id"]:p for p in json.load(open(_h+"/out/loom.json"))["parts"]}; Z=np.load(W.O+"/loom.npz")
MAIN,NODE=(5.,249.5,283.),(8.2,437.,468.); u=lambda v:np.asarray(v,float)/np.linalg.norm(v)
ROWS=[("spine","b",38,"v6a",1,"main_knee_node",MAIN),("knee_angle","b",38,"v4a",0,"main_knee_angle",MAIN),("load_cell","a",38,"v4a",2,"main_load_cell",MAIN),("brake_lead","b",38,"v2a",0,"main_brake",MAIN),("ankle_angle","a",24,"v6a",2,"main_ankle_angle",MAIN),("spine","a",46,"v6a",0,"node_trunk",NODE),("node_supply_plus","b",46,"vp2a",0,"node_supply",NODE)]
def rot(a,d): a=u(a); d=np.radians(d); K=np.array([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]]); return np.eye(3)+np.sin(d)*K+(1-np.cos(d))*K@K
def swept(P,b,r=0.): return ((P[:,0]>b[0]-r)&(P[:,2]>b[1]-r)&(P[:,2]<b[2]+r)).any()
if __name__=="__main__":
    t0=time.time(); F=W.Field(skip=("loom","boards","covers","socket")); GN=list(F.g); DD=nb.typed.List([F.g[g][0] for g in GN]); LO=nb.typed.List([np.asarray(F.g[g][1],float) for g in GN]); I=np.repeat(np.eye(3)[None],len(GN),0); O=np.zeros((len(GN),3)); done=[]; out={}
    for id,side,tail,k,m,port,B in ROWS:
        c=C[id]; P=np.array(c["path"]); P=P[::-1] if side=="a" else P; s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; n=int(tail/1.2)+1; T=W.resample(np.array([[np.interp(x,s,P[:,j]) for j in range(3)] for x in np.linspace(s[-1]-tail,s[-1],4*n)]),n); h=tail/(n-1); p=np.array(PT[port]["at"]); o=np.array(PT[port]["out"],float)
        X=np.array(LM[k+"_plug"]["T"][m]).reshape(3,4); V=Z[k+"_plug:v"]@X[:,:3].T+X[:,3]; V=V[np.linspace(0,len(V)-1,min(len(V),400)).astype(int)]; mid=(V.min(0)+V.max(0))/2; EI,wt=R.stiff(c); r=c["thick"]/2 if c["n"]>1 else 1.4; best=None; tried=0; mv=np.ones(n,bool); mv[[0,1,-2,-1]]=False
        rng=np.random.default_rng(3); A=[(a,d) for a in((0,1,0),(0,0,1),(1,0,0),(1,1,0),(1,-1,0),(0,1,1),(0,1,-1)) for d in(0,45,90,135,180,-45,-90,-135)]
        for _ in range(20000):
            ax,dg=A[rng.integers(len(A))]; M=rot(ax,dg); q=T[0]+rng.uniform(-1,1,3)*tail; V1=(V-mid)@M.T+q
            if V1[:,2].max()>B[1]-.5 or V1[:,0].max()>45: continue
            e=(T[-2:]-mid)@M.T+q
            if swept(e,B,r) or np.linalg.norm(e[1]-T[0])>.93*tail: continue
            if F.dist(V1)[0].min()<.4 or any(np.linalg.norm(V1[:,None]-w[None],axis=2).min()<.8 for w in done): continue
            if any(F.dist(V1+[x,0,0])[0].min()<.2 for x in range(4,48,4)): continue
            tried+=1; t=np.linspace(0,1,n)[:,None]; g=np.linalg.norm(e[1]-T[0]); D0,D1=u(T[1]-T[0]),u(e[1]-e[0]); H=T[0]*(2*t**3-3*t**2+1)+e[1]*(3*t**2-2*t**3)+D0*g*1.3*(t**3-2*t**2+t)+D1*g*1.3*(t**3-t**2); H=W.resample(H,n); H[:2]=T[:2]; H[-2:]=e
            q1,res=R.balance(H,mv,(h,EI,0.,tail,0.,R.NOF,R.NOF,wt,R.NOF,r,np.minimum(np.arange(n),np.arange(n)[::-1])>3,DD,LO,I,O,W.H,np.zeros(0,int),np.zeros((0,3)),np.zeros((0,3)),np.zeros(1,int),np.zeros((0,n))),it=40,tol=1e-3)
            l=W.length(q1); k_=1/max(np.linalg.norm(q1[:-2]-2*q1[1:-1]+q1[2:],axis=1).max()/h**2,1e-6); gap=F.dist(q1[4:-4])[0].min()-r
            if abs(l/tail-1)>.01 or gap<-.15 or swept(q1[3:],B,r) or any(np.linalg.norm(q1[3:,None]-w[None],axis=2).min()<r+.5 for w in done): continue
            if best is None or k_>best[0]: best=(k_,ax,dg,q-mid,mid,q1,V1,gap)
            if tried>250: break
        if best is None: print("NO PLACE",port,tried,"tried",flush=True); continue
        k_,ax,dg,off,pv,q1,V1,gap=best; ok=k_>=3*c["wire"]; done+=[V1,q1[3:]]; out[port]=dict(cable=id,plug=f"{k}_plug[{m}]",pivot=pv.round(3).tolist(),axis=list(ax),deg=dg,offset=off.round(3).tolist(),bend=round(float(k_),1),needs=round(3*c["wire"],1),gap=round(float(gap),2),way=q1.round(2).tolist()); print("ok  " if ok else "TIGHT",port,f"waits {np.round(off,1).tolist()} mm away, turned {dg} about {ax}; bend {k_:.1f} (needs {3*c['wire']:.1f}), {tried} places tried",round(time.time()-t0),"s",flush=True)
    if len(out)==len(ROWS): json.dump(out,open(_h+"/loom_wait.json","w"),indent=1)
    print(len(out),"of",len(ROWS),"have a place",round(time.time()-t0),"s"); sys.exit(len(out)<len(ROWS))
