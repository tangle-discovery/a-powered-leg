"""seatload.py DIR NAME: force and moment each cross member's seat hands over, all cases, taken by nodal forces of the member's own elements at the seat's nodes; and the clamp force friction 0.15 would need if the seat had only friction."""
import sys,os; d,n=sys.argv[1:3]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); os.environ['FE_DIR']=d; import frame as F,numpy as np; F.NU=.32
z=np.load(f"{d}/{n}.sol.npz"); X,T,U=z["X"],z["T"],z["U"]; G,vol=F.grads(X,T); T4=T[:,:4]; c=X[T4].mean(1); E=np.load(f"{d}/{n}.E.npy"); reg=F.places(c); m=reg=="cross members"; nm=[str(q) for q in z["names"]]
Z=dict(arch=(455,500),shelf=(415,455),calf=(330,415),ring=(270,330))
for k,(a,b) in Z.items():
    for s in(1,-1):
        near=(c[:,2]>a-20)&(c[:,2]<b+20)&(c[:,1]*s>0); me=near&m&(c[:,2]>a)&(c[:,2]<b); fr=near&~m; A=np.zeros(len(X),bool); B=A.copy(); A[T[me]]=True; B[T[fr]]=True; i=np.nonzero(A&B)[0]
        if len(i)<10: continue
        P=X[i]; p0=P.mean(0); e=np.nonzero(me)[0]
        print(f"{k} {'left' if s>0 else 'right'}: seat nodes {len(i)}, centre {p0.round(1)}, box {P.min(0).round(1)} {P.max(0).round(1)}")
        for q,name in enumerate(nm):
            S=F.stress(G[e],U[q],T[e])*(E[e]/71000.)[:,None,None,None] if False else F.stress(G,U[q],T)[e]*(E[e]/71000.)[:,None,None,None]
            f=np.einsum("eq,eqab,eqnb->ena" if vol.ndim>1 else "e,eqab,eqnb->ena",vol[e] if vol.ndim>1 else vol[e]/S.shape[1],S,G[e] if G.shape[2]==10 else np.swapaxes(G[e],2,3)); K=np.zeros((len(X),3)); np.add.at(K,T[e].ravel(),f.reshape(-1,3)); g=K[i]; R=g.sum(0); M=np.cross(P-p0,g).sum(0)/1000
            t=np.hypot(R[0],R[2]); r=np.hypot(P[:,0]-p0[0],P[:,2]-p0[2]).mean(); print(f"   {name[:26]:26s} F {R.round()} N  M {M.round(1)} Nm | across {t:.0f} N, twist in seat {abs(M[1]):.1f} Nm at mean radius {r:.1f}; clamp for friction alone ~{(t+abs(M[1])*1000/r)/.15/1000:.0f} kN")
