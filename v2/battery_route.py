"""Pushes the pack's wires clear of every solid and of each other: STAGE=1 python v2/battery.py; python v2/battery_route.py; python v2/battery.py
Reads the ways as battery.py asks for them (~/v2/battery/ropes.json, which STAGE=1 python v2/battery.py writes first) and the pack's own solids, writes v2/battery_ways.json. A wire is a chain of points 1 mm apart, held at its two ends,
pushed out of a field of distances (grid 0.4 mm), kept apart from the others, and smoothed. Combs, clips, saddle and papers are not obstacles: battery_fit.py cuts them to the wires. What counts afterwards is v2/pairs.py."""
import os,json,sys
_h=os.path.dirname(os.path.abspath(__file__)); sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=_h]
import numpy as np, numba as nb
from scipy import ndimage
from scipy.spatial import cKDTree
SOFT=("wire_comb","lead_clip","fuse_saddle","fish_paper","foam","balance_wire","lead_","ntc_","sense_solder","jst_plug","jst_pin","board_sheet","flex"); H=.4; LO=np.array([-7.5,-32.,284.5]); HI=np.array([62.,32.,433.]); GAP=.12
@nb.njit(cache=True)
def fill(D,T,lo,h):
    """+1 or -1 where the upward line of a column crosses a triangle; the running sum is then above 0 inside"""
    nx,ny,nz=D.shape
    for t in range(len(T)):
        ax,ay,az=T[t,0]; bx,by,bz=T[t,1]; cx,cy,cz=T[t,2]; a=(bx-ax)*(cy-ay)-(by-ay)*(cx-ax)
        if abs(a)<1e-9: continue
        for i in range(max(0,int(np.ceil((min(ax,bx,cx)-lo[0])/h))),min(nx-1,int(np.floor((max(ax,bx,cx)-lo[0])/h)))+1):
            for j in range(max(0,int(np.ceil((min(ay,by,cy)-lo[1])/h))),min(ny-1,int(np.floor((max(ay,by,cy)-lo[1])/h)))+1):
                x=lo[0]+i*h; y=lo[1]+j*h; u=((x-ax)*(cy-ay)-(y-ay)*(cx-ax))/a; v=((bx-ax)*(y-ay)-(by-ay)*(x-ax))/a
                if u<0 or v<0 or u+v>1: continue
                k=max(0,int(np.ceil((az+u*(bz-az)+v*(cz-az)-lo[2])/h)))
                if k<nz: D[i,j,k]+=-1 if a>0 else 1
def field():
    N=np.ceil((HI-LO)/H).astype(int); D=np.zeros(N,"i2"); Z=np.load(os.path.expanduser("~/v2/out/battery.npz"))
    for p in json.load(open(_h+"/out/battery.json"))["parts"]:
        if p["id"].startswith(SOFT) and p["id"] not in("lead_pad",): continue
        V,F=Z[p["id"]+":v"],Z[p["id"]+":f"]
        for t in np.array(p["T"]).reshape(-1,3,4): fill(D,(V@t[:,:3].T+t[:,3]+np.array([.0137,.0211,.0173]))[F],LO,H)
    I=np.cumsum(D,2)>0; return (ndimage.distance_transform_edt(~I)-ndimage.distance_transform_edt(I)).astype("f4")*H      # measured to the middle of the nearest cell, so up to half a cell (0.2) more than the true room: good for pushing, not for judging; v2/pairs.py judges
def resample(p,s=1.):
    p=np.array(p,float); a=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]; n=max(4,int(round(a[-1]/s))); return np.stack([np.interp(np.linspace(0,a[-1],n+1),a,p[:,k]) for k in range(3)],1)
if __name__=="__main__":
    from scipy.interpolate import CubicSpline
    R=json.load(open(os.path.expanduser("~/v2/battery/ropes.json"))); S=field(); G=np.stack(np.gradient(S,H),-1); names=[]; W=[]; r=[]
    for i,q in R.items():
        for w in q["ways"]:
            p=np.array(w,float); t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1)**.6)]; W.append(resample(CubicSpline(t,p,bc_type="natural")(np.linspace(0,t[-1],600)))); r.append(q["d"]/2); names.append(i)
    at=np.cumsum([0]+[len(w) for w in W]); X=np.concatenate(W); X0=X.copy(); own=np.repeat(np.arange(len(W)),np.diff(at)); rr=np.array(r)[own]; hold=np.zeros(len(X),bool)
    for k in range(len(W)): n=at[k+1]-at[k]; e=2 if r[k]<.6 else 3; hold[at[k]:at[k]+e]=hold[at[k+1]-(9 if names[k]=='balance_wire_7' else e):at[k+1]]=True      # wire 7 turns down close by a tab of 0.2, which this grid does not feel
    inner=~hold; f=lambda A,x:ndimage.map_coordinates(A,((x-LO)/H).T,order=1,mode="nearest"); IT=int(os.environ.get("IT","2500"))
    for it in range(IT):
        M=np.zeros_like(X); M[1:-1]=(X[:-2]+X[2:])/2-X[1:-1]; L4=np.zeros_like(X); L4[1:-1]=(M[:-2]+M[2:])/2-M[1:-1]; cool=.5 if it<IT*.8 else .15
        X=X+np.where(inner[:,None],M*cool*.5-L4*cool*.5,0)
        d=f(S,X); need=np.maximum(rr+GAP-d,0); g=np.stack([f(G[...,c],X) for c in range(3)],1); g/=np.linalg.norm(g,axis=1)[:,None]+1e-6; X=X+np.where(inner[:,None],g*np.minimum(need,.3)[:,None]*.6,0)
        P=cKDTree(X).query_pairs(2.6,output_type="ndarray"); P=P[own[P[:,0]]!=own[P[:,1]]]
        if len(P):
            a,b=P.T; v=X[a]-X[b]; l=np.linalg.norm(v,axis=1)+1e-6; o=np.maximum(rr[a]+rr[b]+GAP-l,0)[:,None]*v/l[:,None]*.5; mv=np.zeros_like(X); c=np.zeros(len(X)); np.add.at(mv,a,o); np.add.at(mv,b,-o); np.add.at(c,a,o.any(1)); np.add.at(c,b,o.any(1)); X=X+np.where(inner[:,None],mv/np.maximum(c,1)[:,None],0)
    d=f(S,X); O={}; print("wire, length, deepest into a solid (mm, where), nearest other wire's skin")
    for k,i in enumerate(names):
        s=slice(at[k],at[k+1]); w=X[s]; e=(rr[s]-d[s])*inner[s]; j=int(np.argmax(e)); T=cKDTree(X[own!=k]); q,ix=T.query(w,8); c=(q-rr[own!=k][ix]-rr[s][:,None]).min(1); c[~inner[s]]=9; m=int(np.argmin(c)); print(f"  {i:16s} {np.linalg.norm(np.diff(w,axis=0),axis=1).sum():5.0f} {e[j]:6.2f} {w[j].round(1)}  {c[m]:5.2f} {w[m].round(1)}")
        O.setdefault(i,dict(asked=R[i]["ways"],ways=[]))["ways"].append(np.round(resample(w,1.6 if r[k]<.6 else 2.4),2).tolist())
    json.dump(O,open(_h+"/battery_ways.json","w"),separators=(",",":"))
