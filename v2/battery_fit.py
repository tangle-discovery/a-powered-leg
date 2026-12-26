"""The pack's last step: where two pieces of the pack would fill the same place, the softer one gets a hole, seat or notch cut by the harder one itself.
   fit(P)     P: the pieces of the kit, id -> dict with mat, T and "_" (corners, normals, triangles). Changes P, prints what gave way to what, and what is left for a person to settle.
Never cut: screw threads in their nuts and inserts (listed as fits in order/battery.json), and two pieces of the same hardness (printed as a fault)."""
import numpy as np, manifold3d as m3
from math import cos,radians
THREAD=[("tie_rod","holder_4"),("tie_rod","tie_nut"),("case_screw","case_insert"),("board_screw","board_nut"),("fuse_clamp_screw","fuse_blade"),("rail_screw","case_back"),("tab_screw","case_back")]
HARD=dict(steel=9,steel_black=9,steel_ground=9,nickel=9,brass=9,copper_bar=9,copper_wire=9,pcb_gold=8.5,al_bead=9,al_black=8.6,al_milled=8.6,ceramic=8,chip=8,laminations=8,cable_red=7.5,cable_black=7.5,cable_blue=7.5,pcb=7,led=6.5,solder=6,glass=5,ptfe=5,plastic_black=4.5,plastic_white=4.6,nylon=4,cell_wrap=8.2,kapton=2,label=2,foam=1,rubber=2.5,silicone=1.5,rubber_orange=2.5)
OWN=dict(case_front=3,case_back=3,holder_1=3.8,holder_2=3.8,holder_3=3.8,holder_4=3.8,fuse_saddle=3.5,wire_comb=3.4,lead_clip_left=3.4,lead_clip_right=3.4,case_gasket=1.2,plug_rib=3.3,button=2.5,light_post=4.4)
def rank(p): return OWN.get(p["id"],9.5 if p["id"].startswith("cell_") else 7.4 if p["id"].startswith("balance_wire") else HARD.get(p["mat"],4))
def man(V,F):
    for d in(4,3,2):
        U,inv=np.unique(np.round(V,d),axis=0,return_inverse=True); f=inv.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
        try: m=m3.Mesh(U.astype("f4"),f.astype("u4")); m.merge(); q=m3.Manifold(m)
        except Exception: continue
        if q.status()==m3.Error.NoError and q.volume()>0: return q
def skin(m,crease=38.):
    """corners, normals, triangles: smooth within the crease angle, sharp beyond it"""
    q=m.to_mesh(); V=np.asarray(q.vert_properties)[:,:3].astype("f8"); F=np.asarray(q.tri_verts).astype("i8"); A=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]); l=np.linalg.norm(A,axis=1); k=l>1e-12; F,A,l=F[k],A[k],l[k]; U=A/l[:,None]
    c=F.ravel(); f=np.repeat(np.arange(len(F)),3); o=np.argsort(c,kind="stable"); cs=c[o]; st=np.flatnonzero(np.r_[True,cs[1:]!=cs[:-1]]); ln=np.diff(np.r_[st,len(cs)]); rep=np.repeat(ln,ln); a=np.repeat(np.arange(len(cs)),rep); off=np.repeat(np.cumsum(np.r_[0,rep[:-1]]),rep); b=np.repeat(np.repeat(st,ln),rep)+np.arange(len(a))-off
    fa,fb=f[o[a]],f[o[b]]; w=(U[fa]*U[fb]).sum(1)>cos(radians(crease)); N=np.zeros((len(cs),3)); np.add.at(N,a[w],A[fb[w]]); N/=np.linalg.norm(N,axis=1)[:,None]+1e-30; NN=np.empty_like(N); NN[o]=N
    key=np.c_[c,np.round(NN*200).astype("i8")]; _,ix,inv=np.unique(key,axis=0,return_index=True,return_inverse=True); return V[c[ix]].astype("f4"),NN[ix].astype("f4"),inv.reshape(-1,3).astype("i4")
def put(p,m): p["_"]=skin(m); p["solids"]=len(m.decompose()); p["vol_mm3"]=round(m.volume(),3)
def inverse(t): t=np.array(t).reshape(3,4); R=t[:,:3].T; return np.c_[R,-R@t[:,3]]
def fit(P,quiet=False):
    M={i:man(p["_"][0],p["_"][2]) for i,p in P.items()}; bad=[i for i in M if M[i] is None]
    if bad: print("  not closed:",bad)
    A=[]
    for i,p in P.items():
        if M[i] is None: continue
        for t in p["T"]: W=p["_"][0]@np.array(t).reshape(3,4)[:,:3].T+np.array(t).reshape(3,4)[:,3]; A.append((i,np.array(t).reshape(3,4),W.min(0),W.max(0)))
    lo=np.array([a[2] for a in A]); hi=np.array([a[3] for a in A]); cut={}; same={}; thr={tuple(sorted(q)) for q in THREAD}; wm={}
    w=lambda k: wm.setdefault(k,M[A[k][0]].transform(A[k][1])) if k in wm or True else None
    for x in range(len(A)):
        for y in np.flatnonzero(((lo[x]<hi)&(lo<hi[x])).all(1)):
            if y<=x: continue
            a,b=A[x][0],A[y][0]
            if tuple(sorted((a,b))) in thr or (a.startswith("cell_") and b.startswith("cell_")): continue
            for k in(x,y):
                if k not in wm: wm[k]=M[A[k][0]].transform(A[k][1])
            v=(wm[x]^wm[y]).volume()
            if v<.02: continue
            ra,rb=rank(P[a]),rank(P[b])
            if ra==rb or a==b: same[(a,b)]=same.get((a,b),0)+v; continue
            s,h=(x,y) if ra<rb else (y,x); cut.setdefault(A[s][0],[]).append((s,h,v))
    for i in sorted(cut,key=lambda i:-rank(P[i])):       # hardest first, so that a soft one is cut by finished shapes
        v0=M[i].volume(); C=[wm[h].transform(inverse(A[s][1])) for s,h,_ in cut[i]]; m=m3.Manifold.batch_boolean([M[i]]+C,m3.OpType.Subtract); d=m.decompose(); n0=len(M[i].decompose())
        if len(d)>n0: d=sorted(d,key=lambda q:-q.volume())[:n0]; m=m3.Manifold.batch_boolean(d,m3.OpType.Add)
        M[i]=m; put(P[i],m); by={}
        for _,h,v in cut[i]: by[A[h][0]]=round(by.get(A[h][0],0)+v,1)
        if not quiet: print(f"  {i} gives way, {v0:.0f} -> {m.volume():.0f} mm3, to",by)
    print("  SAME HARDNESS, to be settled by hand:",{" ".join(k):round(v,2) for k,v in same.items() if v>.05} or "none")
