"""python making/knee_fe.py [case ...] [-j N]     solved strength of the knee head, its shaft, the crank pin and the socket's wall, on two or three meshes each. The stop arch stands in making/arch_fe.py, with contact in the frame's pockets.
Cases: head shaft pin wall (default: all). Needs gmsh, ccx and pytetwild (environment cad). Solids: $KNEE_FE (default ~/v2/knee/fe): plain copies of the drawn ones without engraving and thread grooves, made by making/knee_solids.py. Writes making/knee_fe.json.
CalculiX, linear elastic, ten-node tetrahedra; meshing, solving and reading are those of analysis/leg2/ankle_fe.py, which first repeats a published test (NAFEMS LE10, 5.38 MPa).
Loads: the lines of ISO 10328 P5 as restated in open papers (research/loads/loads.md; the standard was not read), a stumble of 210 Nm and stairs of 122 Nm at the knee. The outer side is +y: a left leg. Every free body is balanced: what is left over is printed.
Left out: preload of screws, contact that opens, yielding, dents under the stop. The laminate is reckoned as one even material. Nothing has been built or tested."""
import sys,os,json,numpy as np
from math import *
H=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(H); S=os.path.expanduser(os.environ.get("KNEE_FE","~/v2/knee/fe")); os.environ.setdefault("FE_WORK",S+"/work")
CASE=[a for a in sys.argv[1:] if a in("head","shaft","hole","pin","wall")] or ["head","shaft","pin","wall"]
sys.path[:0]=[H,ROOT+"/analysis/leg2"]; import knee_bearing as B, ankle_fe as A, layout as L_
from ankle_fe import mesh,push,mises,say
def solve(tag,X,E,em,fix,loads):
    """ankle_fe.solve with one ccx for each load, FE_SIDE of them side by side (2 unless told, for the memory): a direct solver would take the matrix apart again for every one of them. FE_SOLVER: ITERATIVE CHOLESKY (default), SPOOLES, or MUMPS (making/fe_once.py: every load after one factoring, needs memory)"""
    import subprocess,time; from concurrent.futures import ThreadPoolExecutor; W=A.W; t0=time.time(); N=list(loads); how=os.environ.get("FE_SOLVER","ITERATIVE CHOLESKY"); side=min(len(N),int(os.environ.get("FE_SIDE","2"))); th=max(1,A.J//side)
    if how=="MUMPS": import fe_once; q=fe_once.solve(X,E,em,fix,loads,f"{W}/{tag}",A.J); say(f"    {tag}: {len(X)} nodes, {len(E)} elements, {len(N)} loads, {time.time()-t0:.0f} s, one factoring"); return q
    with open(f"{W}/{tag}.inc","w") as o:
        o.write("*NODE,NSET=NALL\n"); np.savetxt(o,np.c_[np.arange(1,len(X)+1),X],fmt="%d,%.7g,%.7g,%.7g"); o.write("*ELEMENT,TYPE=C3D10,ELSET=ALL\n"); np.savetxt(o,np.c_[np.arange(1,len(E)+1),E+1],fmt="%d",delimiter=",")
        o.write(f"*MATERIAL,NAME=M\n*ELASTIC\n{em[0]},{em[1]}\n*SOLID SECTION,ELSET=ALL,MATERIAL=M\n*BOUNDARY\n")
        for n,d in fix: o.writelines(f"{i+1},{d},{d}\n" for i in n)
    def go(k):
        t=f"{tag}_c{k}"; g=loads[N[k]]; i,j=np.nonzero(g)
        with open(f"{W}/{t}.inp","w") as o: o.write(f"*INCLUDE,INPUT={tag}.inc\n*STEP\n*STATIC,SOLVER={how}\n*CLOAD\n"); o.writelines(f"{a+1},{b+1},{g[a,b]:.8g}\n" for a,b in zip(i,j)); o.write("*NODE FILE\nU\n*EL FILE\nS\n*END STEP\n")
        q=subprocess.run(["ccx",t],cwd=W,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=str(th),CCX_NPROC_EQUATION_SOLVER=str(th)))
        if "*ERROR" in q.stdout or not os.path.exists(f"{W}/{t}.frd"): raise SystemExit("ccx stopped: "+q.stdout[-800:]+q.stderr[-300:])
        r=A.read(f"{W}/{t}.frd",len(X)); [os.remove(f"{W}/{t}{x}") for x in(".frd",".inp",".dat") if os.path.exists(f"{W}/{t}{x}")]; return r[0],r[1]
    with ThreadPoolExecutor(side) as P: R=list(P.map(go,range(len(N))))
    os.remove(f"{W}/{tag}.inc"); say(f"    {tag}: {len(X)} nodes, {len(E)} elements, {len(N)} loads, {time.time()-t0:.0f} s"); return dict(zip(N,R))
K=B.K; V=B.V; O=H+"/knee_fe.json"; OUT=json.load(open(O)) if os.path.exists(O) else {}
r=radians; rotY=lambda v,b:np.array([v[0]*cos(b)+v[2]*sin(b),v[1],-v[0]*sin(b)+v[2]*cos(b)])       # turns about +y by b
MESH="--mesh" in sys.argv                                 # only make the meshes and keep them beside the solids
END=112.
def cases():
    """name: force f at p from the thigh side, and the push of the stop or the drive (point t, force) on the head; all in the frame of the head"""
    C={}
    for n,F,l in(("ultimate line I",4480,B.I),("ultimate line II",4025,B.II),("proof line I",2240,B.I),("proof line II",2013,B.II),("each step line I",1380,B.I)):
        (a,b),(c,d)=l; f,p=B.iso(F,(a,b),(c,d)); t,u=B.stop(); C[n]=(f,p,t,u,"stop")
    def lev(kg,Nm,phi,g=1.1): W=9.81*kg*g; return V(0,-.05*W,-W),V(-1000*Nm/W,25,500),phi
    for n,(f,p,phi) in {"stumble":(V(-295,-374,-1960),V(-210000/1960,25,500),32.),"stairs":lev(100,121.6,60.),"walking":lev(100,55.7,20.)}.items():
        t,u=B.drive(phi); b=r(phi); C[n]=(rotY(f,b),K+rotY(p-K,b),K+rotY(t-K,b),rotY(u,b),"drive")
    # bent to the steel wedges (END in v2/knee.py): he kneels on this knee alone, shin flat on the floor, and sinks back; the whole weight of 100 kg comes down at his hip, 420 along the thigh.
    # The fall: the same push three times over, as when he drops the last hand's breadth onto it. The three is assumed. The motor is taken as dead
    b=r(END); a=r(176.2); W=981.
    for n,k in(("kneel",1.),("fall on the bent knee",3.)): C[n]=(rotY(V(k*W,0,0),b),K+rotY(V(-420*sin(b),25,420*cos(b)),b),K+27.15*V(cos(a),0,sin(a)),V(sin(a),0,-cos(a)),"flex")
    o={}
    for n,(f,p,t,u,how) in C.items():
        q=-np.cross(p-K,f)[1]/np.cross(t-K,u)[1]; R=-(f+q*u); M=-(np.cross(p-K,f)+np.cross(t-K,q*u)); o[n]=dict(f=f,p=p,t=t,Q=q*u,R=R,M=M,how=how)       # R, M: what the shaft gives back to the head
    return o
C=cases()
def field(X,F,sel,f,m,c):
    """a pull or push spread evenly plus one that grows with the distance from c, so that the sum is f and the moment about c is m; exact"""
    g=push(X,F,sel,lambda q,n:np.ones((len(q),3))); w=g[:,0]; i=np.nonzero(w)[0]; assert len(i),"no face found"; d=X[i]-c; W=w[i]
    A6=np.zeros((6,6)); E=np.eye(3)
    for k in range(3): v=np.tile(E[k],(len(i),1))*W[:,None]; A6[:3,k]=v.sum(0); A6[3:,k]=np.cross(d,v).sum(0); v=np.cross(E[k],d)*W[:,None]; A6[:3,3+k]=v.sum(0); A6[3:,3+k]=np.cross(d,v).sum(0)
    x=np.linalg.solve(A6,np.r_[f,m]); o=np.zeros_like(X); o[i]=(x[:3]+np.cross(x[3:],d))*W[:,None]; return o
def three(X): i=lambda p:int(np.linalg.norm(X-np.array(p,float),axis=1).argmin()); lo,hi=X.min(0),X.max(0); a,b,c=i([0,lo[1],K[2]]),i([0,hi[1],K[2]]),i([hi[0],0,K[2]]); return [([a],1),([a],2),([a],3),([b],1),([b],3),([c],3)],[a,b,c]
def left(g,c=K): return round(float(np.linalg.norm(g.sum(0))),2),round(float(np.linalg.norm(np.cross(X_-c,g).sum(0)))/1e3,3)
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","analysis","leg2")); import allow as AL
def for_life(m,N=5e6):
    """largest peak of a stress that swings N times between nothing and that peak (R 0, as every load here does; so it is compared like with like), after the factors for a machined surface, size and 99 % of the pieces (analysis/leg2/allow.py).
    42CrMo4 hardened and tempered: yield 930, strength 1134 and the smooth strain-life line of PMC8472297 (table 2, eq 5-8): amplitude 1711 (2N)^-0.080, 472 at 5 million; mean stress after Goodman"""
    if m!="42CrMo4": return AL.fat_allow(m,N,0.)
    a=1711*(2*N)**-.07995*min(1.,4.51*1134**-.265)*.814*.9; return 2/(1/a+1/1134)
REPEATS=("stairs","walking","each step line I")
def verdict(name,mat,cs):
    """is the peak real, and does it last? cs: {case: [peak on each mesh]}"""
    g={c:100*(v[-1]/max(v[-2],1)-1) if len(v)>1 else None for c,v in cs.items()}; w=max((abs(x) for x in g.values() if x is not None),default=None); al=for_life(mat); o=dict(may_come_5_million_times_MPa=round(al),last_mesh_changes_peak_percent=None if w is None else round(w,1))
    say(f"  {name}: the last mesh changes the peaks by at most {w:.1f} %: "+("they settle, so they are real and count" if w<3.5 else "NOT settled: a sharp corner of the model or a mesh still too coarse") if w is not None else f"  {name}: one mesh")
    o["safety_for_life"]={c:round(al/max(v[-1],1),2) for c,v in cs.items() if c in REPEATS}; say(f"  {name}: 5 million times from nothing to the peak, {al:.0f} MPa allowed: "+", ".join(f"{c} {q}" for c,q in o["safety_for_life"].items())+" times"); return o
def run(name,meshes,em,prep,limit,note,mat=None):
    if not meshes: return
    global X_; res={}; sizes=[]
    for k,(h,(X,E,F)) in enumerate(meshes):
        X_=X; fix,loads,keep=prep(X,F); sizes.append(h)
        for n,g in loads.items(): 
            if k==0: say(f"  {name}, {n}: pushes sum {[round(float(v)) for v in np.abs(g).sum(0)]} N in x, y, z; left over {left(g)[0]} N, {left(g)[1]} Nm")
        s=solve("".join(q for q in name if q.isalnum())+f"_{k}",X,E,em,fix,loads); P=X[E[:,:4]]; vol=np.abs(np.einsum("ij,ij->i",P[:,1]-P[:,0],np.cross(P[:,2]-P[:,0],P[:,3]-P[:,0])))/6; nv=np.zeros(len(X)); [np.add.at(nv,E[:,j],vol/10) for j in range(10)]
        for c,(u,t) in s.items():
            m=np.where(keep,mises(t),0); a=int(m.argmax()); o=np.argsort(-m); top=float(m[o][np.searchsorted(np.cumsum(nv[o]),1.)]); res.setdefault(c,[]).append(dict(size=h,nodes=len(X),peak=round(float(m[a])),at=X[a].round(1).tolist(),but_1mm3=round(top),mm3_above=round(float(nv[m>limit].sum()),2),left_over_N_Nm=left(loads[c]))); say(f"      {name}, size {h}, {c}: peak {m[a]:.0f} MPa at {X[a].round(1).tolist()}")
    for c,v in res.items(): say(f"  {name}, {c}: peak "+" / ".join(str(q["peak"]) for q in v)+f" MPa at {v[-1]['at']}; all but 1 mm3 below "+" / ".join(str(q["but_1mm3"]) for q in v)+f"; limit {limit:.0f}: {limit/max(v[-1]['peak'],1):.2f} times at the peak, {limit/max(v[-1]['but_1mm3'],1):.2f} without the 1 mm3; {v[-1]['mm3_above']} mm3 above it")
    OUT[name]=dict(limit_MPa=limit,note=note,sizes=sizes,cases=res,**(dict(life=verdict(name,mat,{c:[q['peak'] for q in v] for c,v in res.items()})) if mat else {})); json.dump(OUT,open(O,"w"),indent=1)
def gm(tag,sizes):
    import hashlib; k=hashlib.md5(open(f"{S}/{tag}.brep","rb").read()).hexdigest()[:10]; o=[]
    for i,h in enumerate(sizes):
        old=f"{S}/tet_{tag}_{k}_{h}.npz"                    # made once
        if os.path.exists(old): z=np.load(old); m=(z["X"],z["E"],z["F"])
        else:                                               # gmsh may stop the whole program when it cannot bend an edge: a process of its own, and on failure another way of bending
            import subprocess
            for q_,how in[(q_,how) for q_ in(1,.93,.86,.8) for how in((1,0),(4,0),(0,1))]:      # and when two faces' nets cross each other, a slightly finer one
                q=subprocess.run([sys.executable,os.path.abspath(__file__),"--one",f"{S}/{tag}.brep",str(round(h*q_,3)),str(how[0]),str(how[1]),old,"-j",str(A.J)],capture_output=True,text=True)
                if os.path.exists(old): say(f"    {tag}, size {h}: meshed, "+("straight edges" if how[1] else f"curved edges, HighOrderOptimize {how[0]}")); break
                say(f"    {tag}, size {h*q_:.2f}, way {how}: "+(q.stderr.strip().splitlines() or ["no message"])[-1][:120])
            z=np.load(old); m=(z["X"],z["E"],z["F"])
        say(f"    {tag}, size {h}: {len(m[0])} nodes"); o.append((h,m))
    return [] if MESH else o
def wild(tag,man,sizes,eps):
    """tetrahedra from a closed mesh; outer triangles with six nodes, seen from outside"""
    import hashlib; g=man.to_mesh(); V0=np.asarray(g.vert_properties)[:,:3].astype(float); F0=np.asarray(g.tri_verts).astype(np.int32); D=np.linalg.norm(np.ptp(V0,axis=0)); o=[]
    for h in sizes:
        old=f"{S}/tet_{tag}_{hashlib.md5(V0.round(3).tobytes()+F0.tobytes()+repr((h,eps)).encode()).hexdigest()[:10]}.npz"          # made once, on the machine that has the program for it
        if os.path.exists(old): z=np.load(old); X,E,F=z["X"],z["E"],z["F"]; say(f"    {tag}, size {h}: mesh from {os.path.basename(old)}"); o.append((h,(X,E,F))); continue
        import pytetwild; X,T=pytetwild.tetrahedralize(V0,F0,edge_length_abs=h,epsilon=eps/D,num_threads=A.J,stop_energy=20.,quiet=True)[:2]; T=np.asarray(T); v=np.einsum("ij,ij->i",X[T[:,1]]-X[T[:,0]],np.cross(X[T[:,2]]-X[T[:,0]],X[T[:,3]]-X[T[:,0]])); T[v<0]=T[v<0][:,[0,2,1,3]]; k,j=np.unique(T,return_inverse=True); X=X[k]; T=j.reshape(-1,4)
        e=np.array([(0,1),(1,2),(0,2),(0,3),(1,3),(2,3)]); P=np.sort(T[:,e].reshape(-1,2),1); U,inv=np.unique(P,axis=0,return_inverse=True); E=np.c_[T,inv.reshape(-1,6)+len(X)]; X=np.concatenate([X,X[U].mean(1)])
        loc=np.array([[0,2,1,6,5,4],[0,1,3,4,8,7],[1,2,3,5,9,8],[0,3,2,7,9,6]]); Q=E[:,loc].reshape(-1,6); s=np.sort(Q[:,:3],1); _,ix,c=np.unique(s,axis=0,return_index=True,return_counts=True); Q=Q[ix[c==1]]
        say(f"    {tag}, size {h}: volume {abs(v).sum()/6000:.2f} cm3 of {man.volume()/1000:.2f}"); F_=np.c_[Q,np.zeros(len(Q),int)]; np.savez_compressed(old,X=X,E=E,F=F_); o.append((h,(X,E,F_)))
        if MESH: o.pop()
    return o
def head():
    """thigh pushes on the deck, stop or crank pin on the head, the shaft gives the rest back in the clamped bore. All forces are put on, nothing is held but against floating.
    Meshed from the skin, not from the exact faces: where a boss of the knee cap runs out into a rib the exact solid has a face .04 wide, and a mesher that must keep it makes flat elements there; they gave 10,000 MPa at one point and meant nothing"""
    FN=V(-sin(r(176.2)),0,cos(r(176.2))); a=r(-24); n=np.array([sin(a),0,-cos(a)]); seat=K+37.5*V(cos(a),0,sin(a))-n*3.
    def prep(X,F):
        L={}; rr=lambda q,c:np.hypot(q[:,0]-c[0],q[:,2]-c[1]); ex,ez=-34.7,541.4
        for c,d in C.items():
            g=field(X,F,lambda q,m:(abs(q[:,2]-546)<.08)&(m[:,2]>.97)&(abs(q[:,0])<21.5)&(abs(q[:,1])<21.5),d["f"],np.cross(d["p"]-V(0,0,546),d["f"]),V(0,0,546))
            g=g+(field(X,F,lambda q,m:(np.linalg.norm(q-seat,axis=1)<3.05)&(m@n>.95),d["Q"],V(0,0,0),d["t"]) if d["how"]=="stop" else field(X,F,lambda q,m:(abs((q-K)@FN)<.08)&(m@FN>.95)&(abs(q[:,1])>12.6)&(abs(q[:,1])<26.5)&(rr(q,(0,500))>24.9)&(rr(q,(0,500))<29.5),d["Q"],V(0,0,0),d["t"]) if d["how"]=="flex" else field(X,F,lambda q,m:(rr(q,(ex,ez))<6.65)&(abs(m[:,1])<.2),d["Q"],V(0,0,0),V(ex,0,ez)))
            L[c]=g+field(X,F,lambda q,m:(rr(q,(0,500))<11.1)&(rr(q,(0,500))>10.9)&(abs(m[:,1])<.2),-g.sum(0),-np.cross(X-K,g).sum(0),K)
        fix,i=three(X); q=np.linalg.norm(X-seat,axis=1)>4.2; return fix,L,q&(np.linalg.norm(X[:,None]-X[i][None],axis=2).min(1)>2)
    run("head",wild("head",lump("head","head"),SZ["head"],.04),(71.7e3,.33),prep,503.,"7075-T6, yield 503 published typical value (analysis/leg2/allow.py). The metal right round the button's seat (within 4.2 mm) is left out here and worked by hand below",mat="al")
def shaft(tags=(("shaft","shaft"),),near=None):
    def prep(X,F):
        L={}
        for c,d in ((c,d) for c,d in C.items() if near is None or c in('stairs','ultimate line II','fall on the bent knee')):
            g=0; Rb,M=-d["R"],-d["M"]                       # what the head puts on the shaft, about the knee's middle; the bearings answer
            for s in(1,-1): f=V(-(Rb[0]/2-s*M[2]/2/39.5),-Rb[1] if s*Rb[1]>0 else 0,-(Rb[2]/2+s*M[0]/2/39.5)); g=g+field(X,F,lambda q,m,s=s:(abs(np.hypot(q[:,0],q[:,2]-500)-10)<.06)&(q[:,1]*s>35)&(q[:,1]*s<44)&(abs(m[:,1])<.2),f,V(0,0,0),V(0,39.5*s,500))
            L[c]=g+field(X,F,lambda q,m:(abs(np.hypot(q[:,0],q[:,2]-500)-11)<.06)&(abs(m[:,1])<.2),-g.sum(0),-np.cross(X-K,g).sum(0),K)
        fix,i=three(X); keep=np.linalg.norm(X[:,None]-X[i][None],axis=2).min(1)>2; return fix,L,keep if near is None else keep&(np.linalg.norm(np.cross(X-near[0],near[1]),axis=1)<4.5)&(X[:,2]>500)
    for name,tag in tags: run(name,gm(tag,SZ["shaft"]),(210e3,.3),prep,750.,"42CrMo4 hardened and tempered, yield 750: what the standard asks of bars over 16 mm, from memory (no data sheet could be opened; 930 measured in PMC8472297); the head grips it all round, the bearings push on their seats",mat="42CrMo4")
def hole():
    """the same shaft, looked at only round a slanting hole for the thigh cable: without it and with the 4 mm hole"""
    d=V(0,13.5,-23.); shaft((("shaft, hole 4","shaft"),("shaft there, no hole","shaft_nohole")),(V(0,9.5,528),d/np.linalg.norm(d)))
def pin():
    c=(-34.7,541.4)
    def prep(X,F):
        L={}; w=lambda q:np.hypot(q[:,0]-c[0],q[:,2]-c[1])
        for n in("stumble","stairs","walking"):
            Q=float(np.linalg.norm(C[n]["Q"])); d=(0.,1.); g=0
            for y0,y1,f,d in((-8.5,8.5,Q,(0.,1.)),(10.6,21.9,Q/2,(0.,-1.)),(-21.9,-10.6,Q/2,(0.,-1.))): g=g+push(X,F,lambda q,m,y0=y0,y1=y1:(abs(w(q)-5)<.06)&(q[:,1]>y0)&(q[:,1]<y1)&(abs(m[:,1])<.2),lambda q,m,f=f,d=d,y0=y0,y1=y1:-(m*(f/(5*(y1-y0)*pi/2)*np.maximum(0,-(m[:,0]*d[0]+m[:,2]*d[1])))[:,None]))
            L[n]=g-field(X,F,lambda q,m:(abs(w(q)-5)<.06)&(abs(m[:,1])<.2),g.sum(0),np.cross(X-V(c[0],0,c[1]),g).sum(0),V(c[0],0,c[1]))
        i=lambda p:int(np.linalg.norm(X-np.array(p),axis=1).argmin()); a,b,e=i([c[0],-27,c[1]]),i([c[0],27,c[1]]),i([c[0]+5,-26,c[1]]); return [([a],1),([a],2),([a],3),([b],1),([b],3),([e],3)],L,np.linalg.norm(X[:,None]-X[[a,b,e]][None],axis=2).min(1)>2
    run("pin",gm("crank_pin",SZ["pin"]),(210e3,.3),prep,900.,"42CrMo4 hardened and tempered, yield 900 ASSUMED: from memory what the standard asks of bars up to 16 mm, no data sheet could be opened (930 measured in PMC8472297); pushed by the rod eye in the middle, held by both bushes, pressure as a cosine",mat="42CrMo4")
def lump(mod,i):
    import manifold3d as m3; Z=np.load(f"{S}/{mod}.npz"); V0,F0=Z[i+":v"].astype(float),Z[i+":f"]; U,inv=np.unique(np.round(V0,4),axis=0,return_inverse=True); f=inv.reshape(-1)[F0]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; m=m3.Mesh(U.astype("f4"),f.astype("u4")); m.merge(); q=m3.Manifold(m); assert q.volume()>0,q.status(); return q
def wall():
    """the laminate from its foot to the middle of the thigh: pushed at the foot where the anchor sits, held above z 790 as a stiff dummy limb would"""
    w=lump("wall","frame"); w=w.trim_by_plane((0,0,-1),-900.)
    def prep(X,F):
        f=np.unique(F[:,:6]); L={}; rr=np.hypot(X[:,0],X[:,1]); hold=f[(X[f,2]>790)]
        for c in("ultimate line I","ultimate line II","proof line I","proof line II","each step line I"): d=C[c]; p0=V(0,0,612); L[c]=field(X,F,lambda q,m:q[:,2]<616.,-d["f"],-np.cross(d["p"]-p0,d["f"]),p0)
        say(f"    held at {len(hold)} nodes above z 790"); return [(hold,1),(hold,2),(hold,3)],L,(X[:,2]>618)&(X[:,2]<787)
    run("wall",wild("wall",w,SZ["wall"],.08),(45e3,.3),prep,200.,"carbon and epoxy, plies in many directions, reckoned as one even material: 45 GPa, and 200 MPa in push as the limit; both assumed, a workshop breaks strips of its own")
SZ=dict(head=(4.5,2.8,1.9),shaft=(3.,1.8,1.1),pin=(1.,.65,.45),wall=(6.,4.,2.6))
if os.environ.get("FE_CASES"): C={k:v for k,v in C.items() if any(k==q for q in os.environ["FE_CASES"].split(","))}      # only these loads
if "--quick" in sys.argv: SZ={k:v[:1] for k,v in SZ.items()}
if "--two" in sys.argv: SZ={k:v[:2] for k,v in SZ.items()}
def one_mesh(brep,h,opt,lin,out):
    import gmsh; put=gmsh.option.setNumber; gmsh.option.setNumber=lambda k,v: put(k,{"Mesh.HighOrderOptimize":float(opt),"Mesh.SecondOrderLinear":float(lin)}.get(k,v))
    X,E,F=map(np.asarray,mesh("one",float(h),brep=brep)); P=X[E[:,:4]]; J=np.einsum("ij,ij->i",P[:,1]-P[:,0],np.cross(P[:,2]-P[:,0],P[:,3]-P[:,0])); assert (J>0).all() or (J<0).all()
    a,b=.1381966,.5854102; bad=0                              # the four points where ccx looks at an element: a bent edge may turn it inside out there
    for l in((a,a,a),(b,a,a),(a,b,a),(a,a,b)):
        x,y,z=l; w=1-x-y-z; D=np.array([[1-4*w]*3,[4*x-1,0,0],[0,4*y-1,0],[0,0,4*z-1],[4*(w-x),-4*x,-4*x],[4*y,4*x,0],[-4*y,4*(w-y),-4*y],[-4*z,-4*z,4*(w-z)],[4*z,0,4*x],[0,4*z,4*y]]); bad+=int((np.linalg.det(np.einsum("nd,enk->edk",D,X[E]))<=0).sum())
    if len(E)<100: raise SystemExit("empty: the solid was not filled")
    if bad: raise SystemExit(f"{bad} points inside out")
    np.savez_compressed(out,X=X,E=E,F=F)
if __name__=="__main__" and "--one" in sys.argv: k=sys.argv.index("--one"); one_mesh(*sys.argv[k+1:k+6]); sys.exit()
if __name__=="__main__":
    for n,d in C.items(): say(f"{n}: thigh {np.round(d['f']).tolist()} at {np.round(d['p'],1).tolist()}, {d['how']} {np.linalg.norm(d['Q']):.0f} N, shaft gives back {np.round(d['R']).tolist()} N and {np.round(d['M']/1e3,1).tolist()} Nm")
    for c in CASE: say(c); globals()[c]()
    q=float(np.linalg.norm(C["ultimate line II"]["Q"])); OUT["button"]=dict(force_N=round(q),pocket_floor_MPa=round(q/(pi*9)),screw_tip_MPa=round(q/(pi*1.75**2)),screw_shank_MPa=round(q/14.2)); json.dump(OUT,open(O,"w"),indent=1); say("button by hand:",OUT["button"])
