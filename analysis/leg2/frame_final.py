"""python analysis/leg2/frame_final.py [H EPS] [--tiny] [--report]     the strength run of the frozen shank: both side frames, rear wall with its dent, ring, shelf, low rear bridge, the knee's stop arch and the ankle's stop bridge on its steel cross bar, as they stand in v2/out and v2/mesh.
One mesh of ten-node tetrahedra, not refined: edge H (4 mm), surface true within EPS (0.12 mm). CalculiX, elastic. Loads and cases are those of frame.py. Results in frame_final.json.
Joints are glued over the faces that lie on each other (gap under 0.2); no slip, no opening, no contact, and no load per screw comes out. The arch's feet press on the frames' ledges; the bridge bears on the bar, the bar on the steel shoes in the two windows, a strip about 5 wide.
The four screws of the stop bridge are left out, and the bar's ends are drawn 0.5 smaller below and at the sides so that they touch nothing but the shoes. Holes of the other screws stand open.
A first run (25 Dec, 01:21 UTC) was thrown away: between the bar's lower corners and the window there is only 0.1 of air, the mesher had joined the two there, and the bar pulled on metal it does not touch. Now there is 0.6 of air in the model, and the script stops before solving if bar and window share a node below z 175.
Two numbers stand for every place: the stress that all but 2 mm3 of it stays under, and the highest single point. Where only the highest point is over the limit, one mesh cannot tell whether that point is real: such a place counts as not solved.
Nothing has been built or tested."""
import sys,os,json,time,subprocess; os.environ.setdefault("OMP_NUM_THREADS",str(os.cpu_count()))
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); import frame as F, numpy as np, manifold3d as m3
from concurrent.futures import ThreadPoolExecutor
TINY="--tiny" in sys.argv; q=[float(a) for a in sys.argv[1:] if a[0].isdigit()]; H,EPS=q if q else ((10.,.5) if TINY else (4.,.12)); W=os.path.expanduser(os.environ.get("FE_DIR","~/v2/fe")); os.makedirs(W,exist_ok=True); NAME=f"{W}/final_{'tiny' if TINY else 'real'}"
# young, yield, rupture, stress allowed at every step for a year (5 million steps from nothing for steel and titanium: making/arch_fe.py, bar_fe.py; 2 million for aluminium: allow.py scaled to T7351). All textbook values, assumed
AL=(71e3,435.,505.,round(float(F.allow.fat_allow("al",F.STEPS,0.))*505/572,1)); TI=(114e3,828.,895.,230.); ST=(206e3,1300.,1450.,546.)
box=lambda x0,x1,y0,y1,z0,z1:m3.Manifold.cube((x1-x0,y1-y0,z1-z0)).translate((x0,y0,z0)); add=lambda L:m3.Manifold.batch_boolean(L,m3.OpType.Add); say=lambda *a:print(*a,flush=True)
def glue(a,b,n,t=.12):
    """the thin slab between two faces that lie on each other, b in direction n from a"""
    n=np.array(n,float)*t; return a.translate(tuple(n))^b.translate(tuple(-n))
def shape():
    Fr,An,Kn=F.Mod("frame"),F.Mod("ankle"),F.Mod("knee"); L,R=Fr.solid("frame_left"),Fr.solid("frame_right"); ax=lambda i:(lambda T:np.mean([t[:,2]*[1,np.sign(t[1,3]),1] for t in T],0))(Fr.T(i)); B=dict(frame_left=(L,AL),frame_right=(R,AL)); S=[L,R]
    for i,sc in(("rear_wall","wall_screw"),("ring_mid","member_screw_m4"),("shelf_top","member_screw_m4"),("bridge_rear","member_screw_m4_rear")):
        a=Fr.solid(i); n=ax(sc); n/=np.linalg.norm(n)*(-1 if i=="rear_wall" else 1); B[i]=(a,AL); g=[glue(a,f,n*[1,s,1]) for f,s in((L,1),(R,-1))]; say(i,"glued faces, mm3 of slab",[round(q.volume(),1) for q in g]); S+=[a]+g
    a=Kn.solid("stop_arch"); B["stop_arch"]=(a,TI); n=ax("arch_screw_m5"); n/=np.linalg.norm(n); g=[]
    for f,s in((L,1),(R,-1)): g+=[glue(a,f,n*[1,s,1],.08),glue(a,f,(0,0,-1),.05)^box(0,40,-60,60,464,464.8),glue(a,f,(-1,0,0),.05)^box(8.6,9.2,-60,60,464,488)]
    say("arch",[round(q.volume(),1) for q in g]); S+=[a]+g
    b=An.solid("stop_bridge")-box(-60,60,19.2,40,140,180)-box(-60,60,-40,-19.2,140,180); c=An.solid("cross_bar"); end=add([box(-20,20,19.9,60,160,190),box(-20,20,-60,-19.9,160,190)]); c=(c-end)+(c^c.translate((.5,0,.55))^c.translate((-.5,0,.55))^end); B["stop_bridge"]=(b,ST); B["cross_bar"]=(c,ST); g=[glue(b,c,(0,0,1),.05)]
    for d,f in(("left",L),("right",R)):
        for w in("inside","outside"): h=Fr.solid(f"bar_shoe_{w}_{d}"); B[f"bar_shoe_{w}_{d}"]=(h,ST); g+=[h,glue(c,h,(0,0,1),.06),glue(h,f,(0,0,1),.06)]
    say("bridge, bar, shoes",[round(q.volume(),1) for q in g]); S+=[b,c]+g; m=add(S); d=sorted(m.decompose(),key=lambda a:-a.volume()); say("bodies",len(d),[round(q.volume()/1000,2) for q in d[:4]],"cm3"); assert len(d)==1 or d[1].volume()<5,"a part is loose"; return d[0],B
def depth(m,P):
    """distance to the solid's skin; -1 inside, 9 where it is far away"""
    import vtk; from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray as ids
    g=m.to_mesh(); V=np.asarray(g.vert_properties)[:,:3].astype(float); T=np.asarray(g.tri_verts).astype(np.int64); o=np.full(len(P),9.); lo,hi=V.min(0)-.5,V.max(0)+.5; k=np.nonzero(((P>lo)&(P<hi)).all(1))[0]
    if not len(k): return o
    pd=vtk.vtkPolyData(); p=vtk.vtkPoints(); p.SetData(numpy_to_vtk(V,deep=1)); pd.SetPoints(p); ca=vtk.vtkCellArray(); ca.SetCells(len(T),ids(np.c_[np.full(len(T),3),T].ravel(),deep=1)); pd.SetPolys(ca)
    f=vtk.vtkImplicitPolyDataDistance(); f.SetInput(pd); a=numpy_to_vtk(P[k],deep=1); r=vtk.vtkDoubleArray(); f.FunctionValue(a,r); q=vtk.vtkPoints(); q.SetData(a); qd=vtk.vtkPolyData(); qd.SetPoints(q); e=vtk.vtkSelectEnclosedPoints(); e.SetInputData(qd); e.SetSurfaceData(pd); e.SetTolerance(1e-7); e.Update(); o[k]=np.where(vtk_to_numpy(e.GetOutput().GetPointData().GetArray("SelectedPoints"))>0,-1.,np.abs(vtk_to_numpy(r))); return o
def mesh():
    f=NAME+".mesh.npz"
    if os.path.exists(f): z=np.load(f,allow_pickle=True); return z["X"],z["T"],z["body"]
    import pytetwild; m,B=shape(); g=m.simplify(.03).to_mesh(); V=np.asarray(g.vert_properties)[:,:3].astype(float); T=np.asarray(g.tri_verts).astype(np.int32); say("triangles",len(T)); t=time.time(); D=np.linalg.norm(np.ptp(V,axis=0))
    X,T=pytetwild.tetrahedralize(V,T,edge_length_abs=H,epsilon=EPS/D,num_threads=int(os.environ["OMP_NUM_THREADS"]),stop_energy=30.,quiet=True); P=X[T]; v=np.einsum("ij,ij->i",P[:,1]-P[:,0],np.cross(P[:,2]-P[:,0],P[:,3]-P[:,0]))/6; T[v<0]=T[v<0][:,[0,2,1,3]]
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components as cc
    n,l=cc(coo_matrix((np.ones(3*len(T)),(np.repeat(T[:,0],3),T[:,1:].ravel())),(len(X),)*2),False); w=np.bincount(l[T[:,0]],abs(v),n); k=l[T[:,0]]==w.argmax(); say(len(T),"tetrahedra, volume",round(abs(v).sum()/1000,2),"of",round(m.volume()/1000,2),"cm3; loose ones dropped",int((~k).sum()),f"{time.time()-t:.0f} s"); T=T[k]; u,i=np.unique(T,return_inverse=True); X=X[u]; T=i.reshape(-1,4)
    c=X[T].mean(1); body=name(c,B); X,T=F.second(X,T); np.savez(f,X=X,T=T,body=body); check(X,T,body); return X,T,body
def name(c,B):
    """whose metal each element is: the solid it lies in, a glued slab goes to the nearer side"""
    k=list(B); d=np.array([depth(B[n][0],c) for n in k]); return np.array(k,object)[d.argmin(0)]
def check(X,T,body):
    b=body.astype(str); fr=np.unique(T[np.char.startswith(b,"frame_")]); n=np.intersect1d(np.unique(T[b=="cross_bar"]),fr); n=n[(X[n][:,2]<175)&(np.abs(X[n][:,1])>19.9)]; m=np.intersect1d(np.unique(T[b=="stop_bridge"]),fr); say("nodes that bar and window share below z 175:",len(n),"; bridge and frames:",len(m))
    if len(n): raise SystemExit("the mesher has joined the bar's lower edge and the window: "+str(X[n][:5].round(1).tolist()))
MAT=dict(rear_wall=AL,ring_mid=AL,shelf_top=AL,bridge_rear=AL,stop_arch=TI,stop_bridge=ST,cross_bar=ST,frame_left=AL,frame_right=AL); mat=lambda b:MAT.get(b,ST)
def ccx(X,T,body,held,Q):
    E=np.array([mat(b)[0] for b in body]); mf=NAME+".msh"; th=int(os.environ["OMP_NUM_THREADS"]); par=max(1,min(len(Q),th//4))
    with open(mf,"w") as o:
        o.write("*NODE,NSET=ALL\n"); np.savetxt(o,np.c_[np.arange(1,len(X)+1),X],fmt="%d,%.7f,%.7f,%.7f")
        for i,e in enumerate(np.unique(E)): j=np.nonzero(E==e)[0]; o.write(f"*ELEMENT,TYPE=C3D10,ELSET=B{i}\n"); np.savetxt(o,np.c_[j+1,T[j]+1],fmt="%d",delimiter=","); o.write(f"*MATERIAL,NAME=M{i}\n*ELASTIC\n{e:.0f}.,{F.NU}\n*SOLID SECTION,ELSET=B{i},MATERIAL=M{i}\n")
        o.write("*BOUNDARY\n"+"".join(f"{n+1},{a},{b}\n" for n,a,b in held)+"*NSET,NSET=HELD\n"+",".join(str(n+1) for n,_,_ in held)+"\n")
    def one(k):
        t=time.time(); n=f"{NAME}_{k}"; i=np.nonzero(np.abs(Q[k]).sum(1))[0]; b=os.path.basename(n)
        with open(n+".inp","w") as o: o.write(f"*INCLUDE,INPUT={os.path.basename(mf)}\n*STEP\n*STATIC\n*CLOAD\n"); np.savetxt(o,np.c_[np.repeat(i+1,3),np.tile([1,2,3],len(i)),Q[k][i].ravel()],fmt="%d,%d,%.8g"); o.write("*NODE PRINT,NSET=ALL\nU\n*NODE PRINT,NSET=HELD,TOTALS=ONLY\nRF\n*END STEP\n")
        r=subprocess.run(["ccx","-i",b],cwd=W,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=str(max(1,th//par)))); assert "Job finished" in r.stdout,r.stdout[-1500:]+r.stderr[-500:]
        U=np.zeros((len(X),3)); on=False; rf=None
        for l in open(n+".dat"):
            q=l.split()
            if l.lstrip().startswith("displacements"): on=True
            elif "force" in l: on=False
            elif on and len(q)==4: U[int(q[0])-1]=[float(v) for v in q[1:]]
            elif not on and len(q)==3: rf=[round(float(v),2) for v in q]
        for e in("inp","dat","frd","cvg","sta","12d"):
            if os.path.exists(f"{n}.{e}"): os.remove(f"{n}.{e}")
        say(f"   case {k}: {time.time()-t:.0f} s, the three held nodes bear N",rf); return U
    with ThreadPoolExecutor(par) as ex: return np.array(list(ex.map(one,range(len(Q)))))
def main():
    X,T,body=mesh(); T4=T[:,:4]; say(len(T),"elements",len(X),"nodes",{str(k):int(v) for k,v in zip(*np.unique(body.astype(str),return_counts=True))})
    s=open(F.__file__).read(); i=s.index("def pressing("); j=s.index("# ----",i); s=s[i:j]
    for a,b in(("ktrun=(*L.K_TRUN,8.1,30.2,42.)","ktrun=(*L.K_TRUN,11.,30.4,36.8)"),("atrun=(*L.A_TRUN,6.,28.5,33.)","atrun=(*L.A_TRUN,8.,28.4,33.)"),("(P[:,0]>31.)","(P[:,0]>FRX)"),("(abs(R-r)<.4)","(abs(R-r)<(1.3 if w.endswith('trun') else .5))")): assert a in s; s=s.replace(a,b)      # the seats as they are now
    exec(s,F.__dict__); sn,area=F.skin(X,T,T4); q=X[sn]; F.FRX=min(31.,q[(np.abs(q[:,1])>33)&(np.abs(q[:,2]-F.FRZ)<7)][:,0].max()-1.5); C=F.cases(); C={k:v for k,v in C.items() if not TINY or k.startswith(("stumble","dead"))}; Q=[]; seat={}
    for k,cs in C.items():
        g=np.zeros((len(X),3))
        for wh,fv in F.wrench(cs):
            i,v=F.spread(X,sn,area,wh,fv); assert len(i),wh; seat[wh]=(len(i),round(float(area[i].sum()))); np.add.at(g,i,v)
        left=[float(np.linalg.norm(g.sum(0))),float(np.linalg.norm(np.cross(X-[0,0,300],g).sum(0)))/1000]; say("  ",k,"left over",round(left[0],2),"N",round(left[1],3),"Nm"); assert left[0]<1 and left[1]<1.; Q.append(g)
    say("seats: nodes, mm2",seat); fr=np.zeros(len(X),bool); fr[T[np.isin(body.astype(str),["frame_left","frame_right"])]]=True; near=lambda p:int(np.argmin(np.linalg.norm(X-p,axis=1)+1e9*~fr)); U=ccx(X,T,body,[(near([-25,42,440]),1,3),(near([-25,42,200]),1,2),(near([-25,-42,440]),1,1)],Q)
    np.savez(NAME+".sol.npz",X=X,T=T,body=body.astype(str),U=U,names=np.array(list(C))); report()
def report():
    """the table, from the solution on file"""
    z=np.load(NAME+".sol.npz"); X,T,U,body=z["X"],z["T"],z["U"],z["body"]; T4=T[:,:4]; C=F.cases(); C={str(n):C[str(n)] for n in z["names"]}; b=body.astype(str); G,vol=F.grads(X,T); c=X[T4].mean(1); k_=np.array([mat(v)[0]/F.E for v in b]); reg=b.astype(object); f_=np.char.startswith(b,"frame_"); w_=(np.abs(c[:,0]-2.5)<9.5)&(np.abs(c[:,1])>19)&(c[:,2]>169)&(c[:,2]<187); reg[f_]=[f"{s}: "+("the ankle bar's window" if w else "pads and ribs inside" if p=="cross members" else str(p).split(", ")[-1]) for s,p,w in zip(b[f_],F.places(c[f_]),w_[f_])]
    y,z=c[:,1],c[:,2]; w=b=="rear_wall"; dy=np.maximum(-13.3-y,y-14.); dz=np.maximum(252.-z,z-284.); d=np.maximum(dy,dz); e=w&(np.abs(d)<3.); reg[e]="rear_wall: edge of the dent, 3 mm to both sides"; reg[w&(d<=-3.)]="rear_wall: floor of the dent"; reg[w&~e&(d>0)]="rear_wall: rest"; reg[np.char.startswith(b,"bar_shoe")]="shoes"
    rows=[]; mv={}; ends={}; kb=np.nonzero((b=="cross_bar")|(b=="stop_bridge"))[0]; sh=np.intersect1d(np.unique(T[kb]),np.unique(T[np.setdiff1d(np.arange(len(T)),kb)]))
    for i,n in enumerate(C):
        S=F.stress(G,U[i],T)*k_[:,None,None,None]; dv=S-np.trace(S,axis1=2,axis2=3)[...,None,None]/3*np.eye(3); q=np.sqrt(1.5*np.einsum("eqab,eqab->eq",dv,dv)).max(1); f=np.zeros((len(X),3)); np.add.at(f,T[kb].ravel(),np.einsum("e,eqab,eqnb->ena",vol[kb]/4,S[kb],G[kb]).reshape(-1,3))
        ends[n]={d_:dict(force_N=f[g].sum(0).round().tolist(),moment_Nm=(np.cross(X[g]-[2.5,e_*27.,178.],f[g]).sum(0)/1000).round(1).tolist()) for d_,e_ in(("left",1),("right",-1)) for g in[sh[X[sh][:,1]*e_>0]]}; cyc=bool(C[n].get("cyc")); ult=bool(C[n].get("ult")); mv[n]=round(float(np.linalg.norm(U[i],axis=1).max()),2)
        for r in sorted(set(reg)-{"shoes"}):
            j=np.nonzero(reg==r)[0]; o=j[np.argsort(-q[j])]; v=np.cumsum(vol[o]); a=o[min(np.searchsorted(v,2.),len(o)-1)]; M=mat(r.split(":")[0]); lim,kind=(M[3],"every step") if cyc else (M[2],"rupture, once") if ult else (M[1],"yield, once")
            rows.append(dict(case=n,place=r,MPa=round(float(q[a]),1),peak_MPa=round(float(q[o[0]]),1),at=[round(float(u),1) for u in c[a]],limit_MPa=lim,limit=kind,safety=round(lim/float(q[a]),2),safety_at_peak=round(lim/float(q[o[0]]),2)))
    rows.sort(key=lambda r:r["safety"]); tab=[]
    for g in dict.fromkeys(r["place"] for r in rows):
        q=[r for r in rows if r["place"]==g]; a,b_=q[0],min(q,key=lambda r:r["safety_at_peak"]); e=lambda r,m:dict(MPa=r[m],limit_MPa=r["limit_MPa"],limit=r["limit"],case=r["case"],at=r["at"]); tab.append(dict(place=g,verdict="does not hold" if a["safety"]<1 else "not solved" if b_["safety_at_peak"]<1 else "holds",safety=a["safety"],**e(a,"MPa"),safety_at_highest_point=b_["safety_at_peak"],highest_point=e(b_,"peak_MPa")))
    D=dict(what=__doc__,note="one mesh, not refined; MPa: all but 2 mm3 of the place lies under it, von Mises; a place whose highest point is over its limit counts as not solved",edge_mm=H,surface_mm=EPS,elements=len(T),nodes=len(X),largest_shift_mm=mv,shoes_on_the_bar_ends=dict(what="what the glued shoes put on the bar's two ends; z down is pressing, z up is pulling, which a loose bar cannot take",cases=ends),places=tab,rows=rows); json.dump(D,open(os.path.join(os.environ.get("OUT",HERE),"frame_final_tiny.json" if TINY else "frame_final.json"),"w"),indent=1)
    line=lambda r:say(f"{r['safety']:6.2f}  ({r['safety_at_peak']:.2f} at the highest point)  {r['MPa']:7.1f} of {r['limit_MPa']:g} MPa, {r['limit']:14} {r['place']:52} {r['case']:48} {r['at']}")
    say("one mesh, not refined. Lowest over all cases: safety where all but 2 mm3 of the place lies under the stress, then at its highest point")
    for t in tab: h=t["highest_point"]; say(f"{t['verdict']:14} {t['place']:48} {t['safety']:5.2f}  {t['MPa']:6.0f} of {t['limit_MPa']:g} MPa, {t['limit']}, {t['case'][:34]:34} {t['at']} | {t['safety_at_highest_point']:5.2f}  {h['MPa']:6.0f} of {h['limit_MPa']:g}, {h['case'][:34]}")
    say("worst 25"); [line(r) for r in rows[:25]]; say("edge of the dent, every case"); [line(r) for r in rows if "edge of the dent" in r["place"]]; say("largest shift, mm",mv)
if __name__=="__main__": report() if "--report" in sys.argv else main()
