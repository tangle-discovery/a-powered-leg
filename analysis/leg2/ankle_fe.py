"""python analysis/leg2/ankle_fe.py [case ...] [-j N]     solved strength of ankle block, shaft and pins on three meshes; the spring bridge with its cross bar stands in bar_fe.py. Cases: le10 shaft forkpin trunnion upper block (default: all). upper is the block alone, linear, held at its screws: the peaks in fork, ears and bores; block adds screws and contact and tells the clamp. Needs gmsh and ccx (environment cad).
Reads the drawn solids analysis/leg2/ankle_fe/*.brep (v2/ankle.py writes them) and the loads in analysis/leg2/foot.json; writes analysis/leg2/ankle_fe.json. Work files in $FE_WORK, else ~/v2/ankle/fe.
CalculiX, linear elastic, small bending, ten-node tetrahedra. First the same meshing, solving and reading reproduces a published test: NAFEMS LE10, thick plate under pressure, 5.38 MPa at one corner point (target and conditions opened: https://ceae-server.colorado.edu/v2016/books/bmk/ch04s02anf10.html ; the ellipses' half axes 2 x 1 and 3.25 x 2.75 m and 0.6 m height are from memory).
Case for the ankle: toes on the ground, motor dead, shank driven into the front stop at 20 degrees; toe_walking, stumble, toe_proof and toe_ultimate (ISO 10328 P5, second hand). Bores are pushed with a cosine pressure, the shaft has rigid supports. The block is solved with its screws pulled tight, on the carbon blade and the titanium plate, the clamp face free to open. Yielding is left out. Nothing has been built or tested."""
import sys,os,json,re,subprocess,time,numpy as np
from math import *
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); H=R+"/analysis/leg2/"; W=os.path.expanduser(os.environ.get("FE_WORK","~/v2/ankle/fe")); os.makedirs(W,exist_ok=True)
J=int(sys.argv[sys.argv.index("-j")+1]) if "-j" in sys.argv else int(os.environ.get("FARM_CPUS",4)); say=lambda *a:print(*a,flush=True)
def mesh(tag,h,brep=None,build=None,curv=14,fine=None,straight=False):
    """ten-node tetrahedra: nodes, elements (CalculiX order), outer triangles (6 nodes) with their face number"""
    import gmsh
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal",0); gmsh.option.setNumber("General.NumThreads",J); gmsh.model.add(tag)
    if brep: gmsh.model.occ.importShapes(brep); gmsh.model.occ.synchronize()
    else: build(gmsh)
    o=gmsh.option.setNumber; o("Mesh.MeshSizeMax",h); o("Mesh.MeshSizeMin",h/5); o("Mesh.MeshSizeFromCurvature",curv); o("Mesh.Algorithm3D",1); o("Mesh.ElementOrder",2); o("Mesh.SecondOrderLinear",int(straight)); o("Mesh.HighOrderOptimize",int(not straight))          # straight edges where curved ones fold on small fillets
    gmsh.model.mesh.generate(3); t,x,_=gmsh.model.mesh.getNodes(); m=np.zeros(int(t.max())+1,int); m[t.astype(int)]=np.arange(len(t)); X=x.reshape(-1,3)
    e=m[gmsh.model.mesh.getElementsByType(11)[1].astype(int)].reshape(-1,10)[:,[0,1,2,3,4,5,6,7,9,8]]; F=[]
    for _,s in gmsh.model.getEntities(2):
        q=gmsh.model.mesh.getElementsByType(9,s)[1]
        if len(q): F.append(np.c_[m[q.astype(int)].reshape(-1,6),np.full(len(q)//6,s)])
    F=np.concatenate(F); u=np.unique(e); k=np.zeros(len(X),int)-1; k[u]=np.arange(len(u)); gmsh.finalize(); return X[u],k[e],np.c_[k[F[:,:6]],F[:,6]]
def push(X,F,sel,p):
    """nodal forces of a traction p(points, outward normals) [MPa vectors] on the outer triangles whose middle passes sel; three-point rule, corners and edge nodes"""
    P=X[F[:,:6]]; c=P[:,3:].mean(1); n=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]); A=np.linalg.norm(n,axis=1)/2; n=n/(2*A[:,None]); k=sel(c,n); f=np.zeros_like(X); a=0.
    for i,(u,v) in enumerate(((1/6,1/6),(2/3,1/6),(1/6,2/3))):
        w=1-u-v; N=np.array([w*(2*w-1),u*(2*u-1),v*(2*v-1),4*u*w,4*u*v,4*v*w]); q=np.einsum("i,kij->kj",N,P[k]); t=p(q,n[k])*(A[k]/3)[:,None]
        for j in range(6): np.add.at(f,F[k,j],t*N[j])
    return f
def read(path,n):
    """displacements and stresses at the nodes, one pair for each step"""
    out=[]; cur=None
    for l in open(path):
        if l.startswith(" -4"):
            cur={"DISP":0,"STRESS":1}.get(l.split()[1])
            if cur is not None: out.append(np.zeros((n,3 if cur==0 else 6)))
        elif l.startswith(" -1") and cur is not None: m=out[-1].shape[1]; out[-1][int(l[3:13])-1]=[float(l[13+12*i:25+12*i]) for i in range(m)]
        elif l.startswith(" -3"): cur=None
    return out
def solve(tag,X,E,em,fix,loads):
    """fix: list of (nodes, direction 1..3); loads: name -> nodal forces. Gives for each load displacements and stresses at the nodes, forces at the held nodes are in the balance"""
    f=f"{W}/{tag}"; t0=time.time()
    with open(f+".inp","w") as o:
        w=lambda s:o.write(s+"\n"); w("*NODE,NSET=NALL"); np.savetxt(o,np.c_[np.arange(1,len(X)+1),X],fmt="%d,%.7g,%.7g,%.7g"); w("*ELEMENT,TYPE=C3D10,ELSET=ALL"); np.savetxt(o,np.c_[np.arange(1,len(E)+1),E+1],fmt="%d",delimiter=",")
        w(f"*MATERIAL,NAME=M\n*ELASTIC\n{em[0]},{em[1]}\n*SOLID SECTION,ELSET=ALL,MATERIAL=M\n*BOUNDARY")
        for n,d in fix: o.writelines(f"{i+1},{d},{d}\n" for i in n)
        for g in loads.values():
            w("*STEP\n*STATIC,SOLVER="+os.environ.get("FE_SOLVER","ITERATIVE CHOLESKY")+"\n*CLOAD,OP=NEW"); i,j=np.nonzero(g); o.writelines(f"{a+1},{b+1},{g[a,b]:.8g}\n" for a,b in zip(i,j)); w("*NODE FILE\nU\n*EL FILE\nS\n*END STEP")
    r=subprocess.run(["ccx",tag],cwd=W,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=str(J),CCX_NPROC_EQUATION_SOLVER=str(J)))
    if "*ERROR" in r.stdout or not os.path.exists(f+".frd"): raise SystemExit("ccx stopped: "+r.stdout[-800:]+r.stderr[-300:])
    out=read(f+".frd",len(X))
    for x in(".frd",".inp",".dat"): 
        if os.path.exists(f+x): os.remove(f+x)
    say(f"    {tag}: {len(X)} nodes, {len(E)} elements, {time.time()-t0:.0f} s"); return {n:(out[2*i],out[2*i+1]) for i,n in enumerate(loads)}
def mises(s): return np.sqrt(.5*((s[:,0]-s[:,1])**2+(s[:,1]-s[:,2])**2+(s[:,2]-s[:,0])**2)+3*(s[:,3:]**2).sum(1))
OUT={}; path=H+"ankle_fe.json"
if os.path.exists(path): OUT=json.load(open(path))
def save(k,v): OUT[k]=v; json.dump(OUT,open(path,"w"),indent=1)
def trend(v): return f"last step changes it by {100*(v[-1]/v[-2]-1):+.1f} %"
def le10():
    def build(g):
        o=g.model.occ
        def quarter(a,b):
            c=o.addDisk(0,0,0,max(a,b),min(a,b)); 
            if b>a: o.rotate([(2,c)],0,0,0,0,0,1,pi/2)
            return c
        a=quarter(3.25,2.75); b=quarter(2.,1.); p,_=o.cut([(2,a)],[(2,b)]); q=o.addRectangle(0,0,0,5,5); p,_=o.intersect(p,[(2,q)]); t=o.extrude(p,0,0,.3); o.extrude([t[0]],0,0,.3); o.removeAllDuplicates(); o.synchronize()          # two layers, so that nodes stand on the held line at mid height
    v=[]
    for i,h in enumerate((.3,.15,.08)):
        X,E,F=mesh(f"le10_{i}",h,build=build); x,y,z=X.T; e=1e-6; g=push(X,F,lambda c,n:c[:,2]>.599,lambda q,n:np.tile([0,0,-1.],(len(q),1))); T=F[:,:6][np.abs(((X[F[:,:6]][:,:,0]/3.25)**2+(X[F[:,:6]][:,:,1]/2.75)**2)-1).max(1)<1e-4]; out=np.unique(T)
        r=solve(f"le10_{i}",X,E,(210e3,.3),[(np.where(y<e)[0],2),(np.where(x<e)[0],1),(out,1),(out,2),([n for n in out if abs(z[n]-.3)<1e-4],3)],{"p":g})["p"][1]
        D=np.argmin(np.linalg.norm(X-[2,0,.6],axis=1)); v.append(round(float(r[D,1]),3)); say(f"  LE10, size {h}: {v[-1]} MPa at D ({len(X)} nodes)")
    say(f"  target -5.38 MPa: {[f'{100*(abs(q)/5.38-1):+.1f} %' for q in v]}"); save("le10",dict(target=-5.38,sizes=[.3,.15,.08],got=v,error_percent=[round(100*(abs(q)/5.38-1),1) for q in v]))
N=json.load(open(H+"ankle_fe/numbers.json")); FJ=json.load(open(H+"foot.json")); Z0=N["Z0"]; SU,CU=sin(radians(N["FI"])),cos(radians(N["FI"])); PAX=N["PAX"]
RC,EC=18.2,5.; EYE=(-46.,92.); TRUN=(-20.,198.); HS=json.load(open(H+"helper-spring.json"))
def balance(c):
    """forces on the ankle block in its own axes (x forward, z up), N: spring pin, fork pin, shaft; from the floor force. Motor dead at the stop (20 degrees), but walking: 13 degrees, spring as drawn, the drive holds the rest"""
    a=13. if c=="toe_walking" else 20.; r=radians(a); T=np.array([[cos(r),sin(r)],[-sin(r),cos(r)]]); C=np.array(N["CPIN"]); O=np.array([0,Z0]); f=np.array([FJ[c]["fx"],FJ[c]["fz"]],float); at=np.array([FJ[c]["x"],0.]); m=lambda p,q:q[1]*(p[0]-O[0])-q[0]*(p[1]-O[1])
    d=T@np.array([SU,-CU]); M=m(at,f); fork=np.zeros(2)
    if c=="toe_walking":
        F=np.interp(a,HS["angle"],HS["torque_no_friction"])*1e3/abs(m(C,d)); w=np.array(TRUN)-(O+T.T@(np.array(EYE)-O)); u=T@(w/np.hypot(*w)); fork=-(M+F*m(C,d))/m(EYE,u)*u
    else: F=-M/m(C,d)
    pin=F*d; sh=-(f+pin+fork); return dict(floor=f,at=at,pin=pin,fork=fork,shaft=sh,Mfloor=M/1e3,Mpin=m(C,pin)/1e3,Mfork=m(EYE,fork)/1e3,angle=a)
NAMES=("toe_walking","stumble","toe_proof","toe_ultimate"); BAL={c:balance(c) for c in NAMES}; CASES={c:float(np.hypot(*BAL[c]["pin"])) for c in NAMES}
def tell_balance():
    for c,b in BAL.items(): say(f"  balance {c:12s} at {b['angle']:.0f} degrees, N (forward, up): floor {b['floor'].round().tolist()} + spring pin {b['pin'].round().tolist()} + fork pin {b['fork'].round().tolist()} + shaft {b['shaft'].round().tolist()} = 0; Nm about the ankle: {b['Mfloor']:.0f} {b['Mpin']:+.0f} {b['Mfork']:+.0f} = {b['Mfloor']+b['Mpin']+b['Mfork']:.1f}")
def bore(c,r,d,F,y0,y1,skew=0.):
    """pressure in a bore or on a pin round the line (c, along y), pushing in direction d (x,z) with force F spread over y0..y1; skew: moves the middle of the push sideways by this many mm. sign +1 for a bore wall, seen from the solid"""
    d=np.array(d)/np.hypot(*d); L=y1-y0; ym=(y0+y1)/2; p0=F/(r*L*pi/2)
    sel=lambda q,n:(abs(np.hypot(q[:,0]-c[0],q[:,2]-c[1])-r)<.06+.015*r)&(q[:,1]>y0-.01)&(q[:,1]<y1+.01)&(abs(n[:,1])<.2)
    return sel,lambda q,n:-(n*(p0*np.maximum(0,-(n[:,0]*d[0]+n[:,2]*d[1]))*(1+12*skew*(q[:,1]-ym)/L**2))[:,None])
def onbore(X,F,c,r,v,y0,y1):
    """nodal forces of a push v (forward, up; N) in a bore, scaled so that facets lose nothing"""
    g=push(X,F,*bore(c,r,v,float(np.hypot(*v)),y0,y1)); return g*float(np.dot(v,v))/float(g.sum(0)[[0,2]]@v)
def relief(X,g):
    """loads in balance to the last newton: what the mesh leaves over in force and moment is spread over all nodes as a small body force, so that nothing goes through the single nodes that hold the piece"""
    c=X.mean(0); q=X-c; F=-g.sum(0); M=-np.cross(q,g).sum(0); I=(q**2).sum()*np.eye(3)-q.T@q; return g+F/len(X)+np.cross(np.linalg.solve(I,M),q)
def pull(s): return np.linalg.eigvalsh(s[:,[0,3,5,3,1,4,5,4,2]].reshape(-1,3,3))[:,2]          # largest principal stress: what opens a crack (CalculiX order xx yy zz xy yz zx)
import allow as AL
def for_life(m,N=5e6):
    """largest peak that may come N times from nothing, after factors for surface, size and 99 % of the pieces (analysis/leg2/allow.py). hard: rolling bearing steel at 60 HRC, ground: smooth amplitude 800 and strength 2200 MPa ASSUMED, from memory"""
    if m!="hard": return AL.fat_allow(m,N,0.)
    return 2/(1/(800*.9*.9*.814)+1/2200)
EACH=("toe_walking","stairs","busy_step")                                  # cases that come at every step
def run(name,solid,em,sizes,prep,yield_,note,mat=None):
    """the peak is told everywhere, also beside the supports, where the model holds single nodes or cuts edges; whether it settles from mesh to mesh is said"""
    res={}
    for i,h in enumerate(sizes):
        X,E,F=mesh(f"{name}_{i}",h,straight=solid=="block",**(dict(build=solid) if callable(solid) else dict(brep=H+f"ankle_fe/{solid}.brep"))); fix,loads,keep=prep(X,F); r=solve(f"{name}_{i}",X,E,em,fix,loads)
        P=X[E[:,:4]]; vol=np.abs(np.einsum("ij,ij->i",P[:,1]-P[:,0],np.cross(P[:,2]-P[:,0],P[:,3]-P[:,0])))/6; nv=np.zeros(len(X)); [np.add.at(nv,E[:,j],vol/10) for j in range(10)]
        for c,(u,s) in r.items():
            m=mises(s); k=np.where(keep,m,0); a=int(k.argmax()); b=int(m.argmax()); o=np.argsort(-k); top=k[o][np.searchsorted(np.cumsum(nv[o]),1.)]; t=pull(s); d=int(t.argmax()); d2=int(np.where(keep,t,-1e9).argmax())
            res.setdefault(c,[]).append(dict(size=h,nodes=len(X),peak=round(float(k[a])),peak_at=X[a].round(1).tolist(),one_mm3=round(float(top)),pull=round(float(t[d2])),pull_at=X[d2].round(1).tolist(),beside_supports=round(float(m[b])),beside_supports_at=X[b].round(1).tolist(),pull_beside_supports=round(float(t[d])),pull_beside_supports_at=X[d].round(1).tolist(),mm3_above_yield=round(float(nv[m>yield_].sum()),1),moves_mm=round(float(np.linalg.norm(u,axis=1).max()),3),load_N=loads[c].sum(0).round().tolist()))
    for c,v in res.items():
        z=v[-1]; q=lambda k:" / ".join(str(e[k]) for e in v); say(f"  {name} {c}: peak {q('peak')} MPa at {z['peak_at']} ({trend([e['peak'] for e in v]) if len(v)>1 else 'one mesh'}); all but 1 mm3 below {q('one_mm3')}; largest pull {q('pull')} at {z['pull_at']}; with the supports peak {q('beside_supports')} at {z['beside_supports_at']}, pull {q('pull_beside_supports')} at {z['pull_beside_supports_at']}; {z['mm3_above_yield']} mm3 above yield {yield_:.0f}; moves {z['moves_mm']} mm")
    life={}
    if mat:
        al=for_life(mat)
        for c in res:
            v=[e["peak"] for e in res[c]]; g=100*(v[-1]/max(v[-2],1)-1) if len(v)>1 else None; life[c]=dict(peak=v[-1],last_mesh_percent=None if g is None else round(g,1),settled=None if g is None else abs(g)<3.5,once_against_yield=round(yield_/max(v[-1],1),2),**(dict(five_million_times=round(al/max(v[-1],1),2)) if c in EACH else {}))
        say(f"  {name}: five million times from nothing to {al:.0f} MPa allowed: "+", ".join(f"{c} {q['five_million_times']} times"+("" if q["settled"] else " (NOT settled)") for c,q in life.items() if c in EACH))
    save(name,dict(yield_=yield_,note=note,sizes=list(sizes),cases=res,**(dict(may_come_5_million_times_MPa=round(for_life(mat)),verdict=life) if mat else {})))
PRE=(10300.,8300.,12100.,6700.)                                          # preload of one M6 at 8 Nm: friction figure 0.13; 0.16; 0.11; 0.20 if the paste was forgotten (foot.py)
def laminate():
    """stiffness of the blade from single plies: 13 along, 12 at 45 degrees. Ply: Toray T700 with epoxy, table in https://www.mdpi.com/2077-1312/13/9/1737 (compression tests to ASTM D6641)"""
    E1,E2,G,n=128890.,10210.,5840.,.33; q=1-n*n*E2/E1; Q=np.array([E1/q,E2/q,n*E2/q,G]); a=13/25; b=1-a; t=Q[0]+Q[1]; A11=a*Q[0]+b*(t+2*Q[2]+4*G)/4; A22=a*Q[1]+b*(t+2*Q[2]+4*G)/4; A12=a*Q[2]+b*(t+2*Q[2]-4*G)/4; A66=a*G+b*(t-2*Q[2])/4
    return A11-A12**2/A22,A22-A12**2/A11,A66,A12/A22
def stack(h):
    """block, four screws with washers (fused to the head), carbon blade with its four steel bushes, titanium plate: nodes, tetrahedra, material of each, outer triangles with their element and face"""
    import gmsh
    X=[];E=[];mat=[];n0=0
    for part in("top","low"):
        gmsh.initialize(); o=gmsh.option.setNumber; o("General.Terminal",0); o("General.NumThreads",J); gmsh.model.add(part); g=gmsh.model.occ; ZF=N["ZF"]; B=N["BOLTS"]
        if part=="top":
            v=[q for q in g.importShapes(H+"ankle_fe/block.brep") if q[0]==3]; t=[]
            for x,y in B:
                w,_=g.cut([(3,g.addCylinder(x,y,ZF+8,0,0,1.6,6.))],[(3,g.addCylinder(x,y,ZF+7,0,0,3,2.53))]); w,_=g.fuse(w,[(3,g.addCylinder(x,y,ZF+9.6,0,0,6.,5.))]); t+=w; t.append((3,g.addCylinder(x,y,ZF+9.6,0,0,-25.,2.53)))
        else:
            pl=g.cut([(3,g.addBox(-43,-24.9,ZF-16,80,49.8,8))],[(3,g.addBox(2,-13,ZF-17,14,26,4.2))]+[(3,g.addCylinder(x,y,ZF-17,0,0,10,2.53)) for x,y in B])[0]
            v=g.cut([(3,g.addBox(-43,-26,ZF-8,93,52,8))],[(3,g.addCylinder(x,y,ZF-9,0,0,10,4.5)) for x,y in B])[0]; t=pl
            for x,y in B: t+=g.cut([(3,g.addCylinder(x,y,ZF-8,0,0,8,4.5))],[(3,g.addCylinder(x,y,ZF-9,0,0,10,3.2))])[0]
        g.fragment(v,t); g.synchronize(); o("Mesh.MeshSizeMax",h); o("Mesh.MeshSizeMin",h/4 if h<7 else 3.); o("Mesh.MeshSizeFromCurvature",10 if h>7 else 15); o("Mesh.Algorithm3D",1); o("Mesh.ElementOrder",2); o("Mesh.SecondOrderLinear",1); o("Mesh.HighOrderOptimize",0); gmsh.model.mesh.generate(3)          # straight edges: curved ones fold on the block's small fillets
        t,x,_=gmsh.model.mesh.getNodes(); m=np.zeros(int(t.max())+1,int); m[t.astype(int)]=np.arange(len(t)); xx=x.reshape(-1,3); EE=[];MM=[]
        for _,V in gmsh.model.getEntities(3):
            e=gmsh.model.mesh.getElementsByType(11,V)[1]
            if not len(e): continue
            e=m[e.astype(int)].reshape(-1,10)[:,[0,1,2,3,4,5,6,7,9,8]]; b=gmsh.model.getBoundingBox(3,V); wx=b[3]-b[0]
            k=("block" if wx>50 else "shank" if b[5]-b[2]>20 else "head") if part=="top" else ("blade" if wx>90 else "plate" if wx>60 else "bush"); EE.append(e); MM+=[k]*len(e)
        e=np.concatenate(EE); u=np.unique(e); k=np.full(len(xx),-1); k[u]=np.arange(len(u))+n0; X.append(xx[u]); E.append(k[e]); mat+=MM; n0+=len(u); gmsh.finalize()
    X=np.concatenate(X); E=np.concatenate(E); mat=np.array(mat); FC=np.array([[0,1,2,4,5,6],[0,3,1,7,8,4],[1,3,2,8,9,5],[2,3,0,9,7,6]]); al=E[:,FC].reshape(-1,6); el=np.repeat(np.arange(len(E)),4); fn=np.tile(np.arange(1,5),len(E)); _,ix,ct=np.unique(np.sort(al[:,:3],1),axis=0,return_index=True,return_counts=True); k=ix[ct==1]
    F=al[k].copy(); P=X[F[:,:3]]; c=X[E[el[k],:4]].mean(1); w=np.einsum("ij,ij->i",np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]),P.mean(1)-c)<0; F[w]=F[w][:,[0,2,1,5,4,3]]; return X,E,mat,F,el[k],fn[k]          # normals outwards
def block():
    tell_balance(); Ex,Ey,Gxy,nu=laminate(); say(f"  blade of 13 plies along and 12 at 45 degrees: {Ex/1e3:.0f} GPa along, {Ey/1e3:.0f} across, shear {Gxy/1e3:.0f}"); res={}; AS=20.1; ZF=N["ZF"]; BL=N["BOLTS"]; MESHES={}
    def once(tag,h,names,dT):
        if h not in MESHES: MESHES[h]=stack(h)
        X,E,mat,F,fe,fn=MESHES[h]; c=X[F[:,:3]].mean(1); P=X[F[:,:3]]; n=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]); n/=np.linalg.norm(n,axis=1)[:,None]; fm=mat[fe]; r=np.min([np.hypot(c[:,0]-x,c[:,1]-y) for x,y in BL],0); L={}
        S=dict(SLA=(fm=="block")&(abs(c[:,2]-ZF)<.01),MAS=np.isin(fm,["blade","bush"])&(abs(c[:,2]-ZF)<.01),THR=(fm=="shank")&(c[:,2]<ZF-8)&(abs(n[:,2])<.3),BOR=(fm=="plate")&(r<2.6)&(abs(n[:,2])<.3)); FB=F[fm=="block"]; FL=F[fm=="blade"]
        for k in names:
            b=BAL[k]; h_=lambda v:float(np.hypot(*v)); g=np.zeros_like(X)
            for y0,y1 in((-12.6,-8.3),(8.3,12.6)): g+=onbore(X,FB,N["CPIN"],N["RP"]+.01,b["pin"]/2,y0,y1)
            if h_(b["fork"])>1:
                for y0,y1 in((-15.,-5.7),(5.7,15.)): g+=onbore(X,FB,EYE,5.53,b["fork"]/2,y0,y1)
            g+=onbore(X,FB,(0,Z0),7.51,b["shaft"],-12.6,12.6); A=52*8.; I=52*8**3/12; M=b["floor"][1]*(b["at"][0]-50)+b["floor"][0]*(ZF-4)
            g+=push(X,FL,lambda q,m_:abs(q[:,0]-50)<.01,lambda q,m_:np.c_[b["floor"][0]/A-M*(q[:,2]-ZF+4)/I,0*q[:,0],np.full(len(q),b["floor"][1]/A)])
            say(f"    {tag} {k}: sum of the forces put on the mesh {g.sum(0).round(1).tolist()} N, moments about the ankle {(np.cross(X-[0,0,Z0],g).sum(0)/1e3).round(2).tolist()} Nm"); L[k]=g
        blk=np.zeros(len(X),bool); blk[E[mat=="block"]]=True; near=lambda p:int(np.where(blk,np.linalg.norm(X-p,axis=1),1e9).argmin())+1; a,b_,c_=near([-46,-15,83]),near([-46,15,83]),near([-20,-15,80]); f=f"{W}/{tag}"; t0=time.time()
        with open(f+".inp","w") as o:
            w=lambda q:o.write(q+"\n"); w("*NODE,NSET=NALL"); np.savetxt(o,np.c_[np.arange(1,len(X)+1),X],fmt="%d,%.7g,%.7g,%.7g")
            for k in np.unique(mat): w(f"*ELEMENT,TYPE=C3D10,ELSET=E{k}"); q=np.where(mat==k)[0]; np.savetxt(o,np.c_[q+1,E[q]+1],fmt="%d",delimiter=",")
            for k,v in S.items(): assert v.any(),k; w(f"*SURFACE,NAME={k},TYPE=ELEMENT"); o.writelines(f"{e+1},S{q}\n" for e,q in zip(fe[v],fn[v]))
            for k,(e,q) in dict(block=(71e3,.33),head=(206e3,.3),bush=(206e3,.3),plate=(114e3,.34),shank=(206e3,.3)).items(): w(f"*MATERIAL,NAME=M{k}\n*ELASTIC\n{e},{q}\n*EXPANSION,TYPE=ORTHO\n0.,0.,{1e-5 if k=='shank' else 0.}")
            w(f"*MATERIAL,NAME=Mblade\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n{Ex:.0f},{Ey:.0f},10210.,{nu:.3f},.3,.3,{Gxy:.0f},4900.,\n4900.,0.\n*EXPANSION,TYPE=ORTHO\n0.,0.,0.")
            for k in np.unique(mat): w(f"*SOLID SECTION,ELSET=E{k},MATERIAL=M{k}")
            w("*TIE,NAME=T1,POSITION TOLERANCE=.8,ADJUST=NO\nTHR,BOR\n*SURFACE INTERACTION,NAME=I1\n*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n1.E6\n*CONTACT PAIR,INTERACTION=I1,TYPE=SURFACE TO SURFACE\nSLA,MAS\n*INITIAL CONDITIONS,TYPE=TEMPERATURE\nNALL,0."); w(f"*BOUNDARY\n{a},1,3\n{b_},1\n{b_},3\n{c_},3")
            for g in [None]+list(L.values()):
                w("*STEP,INC=200\n*STATIC\n.5,1.\n*TEMPERATURE\nNALL,%.5g"%(-dT))
                if g is not None: w("*CLOAD,OP=NEW"); i_,j_=np.nonzero(g); o.writelines(f"{x+1},{y+1},{g[x,y]:.8g}\n" for x,y in zip(i_,j_))
                w("*NODE FILE,FREQUENCY=999\nU\n*EL FILE,FREQUENCY=999\nS\n*END STEP")
        r=subprocess.run(["ccx",tag],cwd=W,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=str(J),CCX_NPROC_EQUATION_SOLVER=str(J)))
        if "*ERROR" in r.stdout or "Job finished" not in r.stdout: raise SystemExit("ccx stopped: "+r.stdout[-1500:]+r.stderr[-300:])
        out=read(f+".frd",len(X)); [os.remove(f+x) for x in(".frd",".inp",".dat") if os.path.exists(f+x)]; assert len(out)==2*(1+len(L)),len(out)
        P4=X[E[:,:4]]; vol=np.abs(np.einsum("ij,ij->i",P4[:,1]-P4[:,0],np.cross(P4[:,2]-P4[:,0],P4[:,3]-P4[:,0])))/6; zc=P4[:,:,2].mean(1); q=(mat=="shank")&(zc>ZF-7)&(zc<ZF+8); bn=np.argmin([np.hypot(P4[:,:,0].mean(1)-x,P4[:,:,1].mean(1)-y) for x,y in BL],0)
        T=[[float((s_[E[q&(bn==k)]][:,:4,2].mean(1)*vol[q&(bn==k)]).sum()/vol[q&(bn==k)].sum()*pi*2.53**2) for k in range(4)] for s_ in out[1::2]]
        say(f"    {tag}: {len(X)} nodes, {len(E)} elements, {time.time()-t0:.0f} s; screw pulls after tightening {[round(t/1e3,2) for t in T[0]]} kN"); return X,E,mat,vol,dict(zip(["preload"]+list(L),zip(out[1::2],T)))
    sizes=SIZES["block"]; nm=len(sizes); dT=PRE[0]/(206e3*pi*2.53**2)/1e-5*1.4
    for _ in range(2): dT*=PRE[0]/np.mean(once("cal",sizes[0],[],dT)[4]["preload"][1])          # how much the shanks must shrink for the wanted preload
    for i,(h,pre) in enumerate([(h,PRE[0]) for h in sizes]+[(sizes[min(1,nm-1)],p) for p in PRE[1:]]):
        X,E,mat,vol,O=once(f"block_{i}",h,NAMES,dT*pre/PRE[0]); B=mat=="block"; bn=np.zeros(len(X),bool); bn[E[B]]=True; nv=np.zeros(len(X)); [np.add.at(nv,E[B][:,j],vol[B]/10) for j in range(10)]
        rb=np.min([np.hypot(X[:,0]-x,X[:,1]-y) for x,y in BL],0); seat=bn&(rb<7.)&(X[:,2]<ZF+8.5); bot=bn&(abs(X[:,2]-ZF)<.01); s0,F0=O["preload"]
        most=lambda v:float(v[np.argsort(-v)][np.searchsorted(np.cumsum(nv[np.argsort(-v)]),1.)])
        for c,(s,T) in O.items():
            m=np.where(bn,mises(s),0); k=np.where(seat,0,m); a=int(k.argmax()); d=np.where(bn&~seat,mises(s-s0)/2,0); b=int(d.argmax())
            q=dict(size=h,nodes=len(X),preload_N=pre,peak=round(float(k[a])),peak_at=X[a].round(1).tolist(),one_mm3=round(most(k)),at_screws=round(float(np.where(seat,m,0).max())),mm3_above_yield=round(float(nv[m>503].sum()),1),screws_kN=[round(t/1e3,2) for t in T],most_added_kN=round(max(t-f for t,f in zip(T,F0))/1e3,2),clamp_face_open_percent=round(100*float((s[bot,2]>-.3).mean())))
            if c=="toe_walking": q.update(swing_MPa=round(float(d[b])),swing_at=X[b].round(1).tolist(),swing_one_mm3=round(most(d)),screw_swing_MPa=round(max(abs(t-f) for t,f in zip(T,F0))/AS/2,1))
            res.setdefault(c,[]).append(q)
        save("block",dict(yield_=503,preloads=list(PRE),sizes=list(sizes),note="7075-T6 block on the carbon blade, titanium plate, four M6 pulled to their preload; face free to open and to slide, friction and the two dowels left out; threads tied; the first rows are the meshes, the last three other preloads on the middle mesh",balance={c:{k:(v.round(1).tolist() if isinstance(v,np.ndarray) else round(float(v),1)) for k,v in b.items()} for c,b in BAL.items()},cases=res))
    for c,v in res.items():
        z=v[nm-1]; say(f"  block {c}: peak "+" / ".join(str(q["peak"]) for q in v)+f" MPa at {z['peak_at']}; all but 1 mm3 below "+" / ".join(str(q["one_mm3"]) for q in v)+f"; under the screws {z['at_screws']}; above yield {[q['mm3_above_yield'] for q in v]} mm3; screws {z['screws_kN']} kN, most added {[q['most_added_kN'] for q in v]}; open {[q['clamp_face_open_percent'] for q in v]} %"+(f"; swing {[q['swing_MPa'] for q in v]} MPa at {z['swing_at']}, all but 1 mm3 below {[q['swing_one_mm3'] for q in v]}; screw swing {[q['screw_swing_MPa'] for q in v]} MPa" if c=="toe_walking" else ""))
def shaft():
    def prep(X,F):
        L={}
        for c in CASES:
            half=float(np.hypot(*BAL[c]["shaft"]))/2; fr=86e3*(BAL[c]["Mfloor"]/479.)/45.2; sk=2*fr*22.6/(2*half); g=0     # one bearing carries half+fr, the other half-fr: the block's push sits off the middle by sk
            for y0,y1,q in((14.6,30.4,half+fr),(-30.4,-14.6,half-fr)): g=g+push(X,F,*bore((0,Z0),7.5,(0,-1.) if q>0 else (0,1.),abs(q),y0,y1))
            m=2*half; k=lambda y:np.clip(1+12*sk*y/25.2**2,-9,9); s,_=bore((0,Z0),7.5,(0,1.),m,-12.6,12.6); p0=m/(7.5*25.2*pi/2)
            def pr(q,n): z=k(q[:,1])*p0; return -(n*np.where(z>0,z*np.maximum(0,-n[:,2]),-z*np.maximum(0,n[:,2]))[:,None])
            L[c]=relief(X,g+push(X,F,s,pr))
        i=lambda p:[int(np.linalg.norm(X-p,axis=1).argmin())]; A=i([0,-30,Z0-5]);B=i([0,30,Z0-5]); G=i([5,-30,Z0]); return [(A,1),(A,2),(A,3),(B,1),(B,3),(G,3)],L,np.linalg.norm(X-X[A[0]],axis=1)>2
    run("shaft","shaft",(206e3,.3),SIZES["shaft"],prep,1500.,"hard steel, yield 1500 MPa assumed. Block and both needle bearings push with pressures in balance; held only against floating away","hard")
def root():
    """the top blade at its clamp, a slice along the foot: 25 plies one by one round their bend, pressed between the block's flange (front edge rounded 1.5) and the titanium plate by the preload of the four screws, contact with friction 0.1. No sideways strain. The foot blade's help is left out. The toe's force comes in where the blade has bent down by 48 degrees"""
    WI=51.4; R0,XB_=32.,36.; L=(NAMES+("busy_step",))[:4]; NP=25; res={}
    E1,E2,G,n=128890.,10210.,5840.,.33; q=1-n*n*E2/E1; Q=np.array([E1/q,E2/q,n*E2/q,G]); t_=Q[0]+Q[1]; A=(t_+2*Q[2]+4*G)/4; B=(t_+2*Q[2]-4*G)/4; Gs=(t_-2*Q[2])/4; E45=A-B*B/A; n45=B/A
    def once(tag,m,pre):
        ns=2*m; X=[];El=[];mat=[];ax=[];key={}
        def grid(xs,zf,name,layer=None,along=None):
            """quadratic bricks one layer thick over corner lines xs (path) and heights zf(i in 0..1) """
            a,b=len(xs)-1,len(layer)-1; xx=np.interp(np.arange(2*a+1)/2,np.arange(a+1),xs); yy=np.interp(np.arange(2*b+1)/2,np.arange(b+1),layer); id_=np.full((2*a+1,3,2*b+1),-1); base=len(X)
            for i in range(2*a+1):
                for k in range(2*b+1):
                    for j in range(3):
                        if (i%2)+(j%2)+(k%2)>1: continue
                        x,z=zf(xx[i],yy[k]); id_[i,j,k]=len(X); X.append((x,j*TH/2,z))
            for i in range(0,2*a,2):
                for k in range(0,2*b,2):
                    g=lambda u,v,w:int(id_[i+u,v,k+w]); El.append([g(0,0,0),g(2,0,0),g(2,2,0),g(0,2,0),g(0,0,2),g(2,0,2),g(2,2,2),g(0,2,2),g(1,0,0),g(2,1,0),g(1,2,0),g(0,1,0),g(1,0,2),g(2,1,2),g(1,2,2),g(0,1,2),g(0,0,1),g(2,0,1),g(2,2,1),g(0,2,1)]); mat.append(name(k//2)); ax.append(along(.5*(xs[i//2]+xs[i//2+1])) if along else 0.)
            return id_
        TH=.5; h=.32/m; gr=lambda a,b,d0,d1:a+(b-a)*np.cumsum(np.r_[0,np.geomspace(d0,d1,max(2,int(abs(b-a)/((d1-d0)/np.log(d1/d0) if abs(d1-d0)>1e-9 else d0))))])/np.sum(np.geomspace(d0,d1,max(2,int(abs(b-a)/((d1-d0)/np.log(d1/d0) if abs(d1-d0)>1e-9 else d0)))))
        sx=np.r_[gr(-43,26,2.,1.*h+.1)[:-1],np.linspace(26,40,int(14/h)+1)[:-1],gr(40,XB_+R0*radians(48),h,1.5*h+.3)]
        thick=lambda x:np.interp(x,(-60,40,102),(8,8,5.6))
        def blade(s_,v):
            n_=(v-.5); a=max(0,(s_-XB_)/R0); xm=s_ if a==0 else XB_+R0*sin(a); w=n_*float(thick(xm)); return (xm+w*sin(a),58-(R0*(1-cos(a)))+w*cos(a))
        bl=grid(sx,blade,lambda k:"p0" if (k//m)%2==0 else "p45",np.linspace(0,1,NP*m+1),lambda s_:max(0,(s_-XB_)/R0)); nb=len(El)
        RE=1.5; bx_=np.r_[gr(-41,26,2.5,.3)[:-1],np.linspace(26,30.5,int(4.5/h/1.3)+1)[:-1],30.5+RE*np.sin(np.linspace(0,pi/2,int(RE*1.6/h/1.3)+2))]
        low=lambda x:62.+(RE-sqrt(max(0.,RE*RE-(x-30.5)**2)) if x>30.5 else 0.); top_=70.; lay=np.r_[0,np.cumsum(np.geomspace(.04,.2,7))]; lay=lay/lay[-1]
        fl=grid(bx_,lambda x,v:(x,low(x)+(top_-low(x))*v),lambda k:"al",lay)
        px=np.r_[gr(-43,26,2.5,.4)[:-1],np.linspace(26,36.7,int(10.7/h/1.3)+1)[:-1],np.linspace(36.7,37,3)]; pt=lambda x:54.-max(0,x-36.7)
        pl=grid(px,lambda x,v:(x,pt(x)-(pt(x)-46.5)*(1-v)),lambda k:"ti",1-lay[::-1])
        X=np.array(X); El=np.array(El); mat_=np.array(mat); ax=np.array(ax); f=f"{W}/{tag}"; t0=time.time(); id0=np.arange(len(El)); nz=NP*m
        blk=id0[:nb].reshape(-1,nz); fb_=id0[nb:nb+(len(bx_)-1)*(len(lay)-1)].reshape(-1,len(lay)-1); pb=id0[nb+fb_.size:].reshape(-1,len(lay)-1)
        with open(f+".inp","w") as o:
            w=lambda q_:o.write(q_+"\n"); w("*NODE,NSET=NALL"); np.savetxt(o,np.c_[np.arange(1,len(X)+1),X],fmt="%d,%.9g,%.9g,%.9g"); sets={}
            for e in range(nb): sets.setdefault((mat_[e],round(float(ax[e]),6)),[]).append(e)
            for e in range(nb,len(El)): sets.setdefault((mat_[e],None),[]).append(e)
            w("*MATERIAL,NAME=Mp0\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n128890.,10210.,10210.,.33,.33,.4,5840.,5840.,\n3600.,0."); w(f"*MATERIAL,NAME=Mp45\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n{E45:.0f}.,{E45:.0f}.,10210.,{n45:.4f},.1,.1,{Gs:.0f}.,4720.,\n4720.,0.\n*MATERIAL,NAME=Mal\n*ELASTIC\n71000.,.33\n*MATERIAL,NAME=Mti\n*ELASTIC\n114000.,.34"); seen=set()
            for i,((ma,a),es) in enumerate(sets.items()):
                w(f"*ELEMENT,TYPE=C3D20,ELSET=S{i}"); [w(f"{e+1},"+",".join(str(v+1) for v in El[e][:15])+",\n"+",".join(str(v+1) for v in El[e][15:])) for e in es]
                if a is not None and a not in seen: seen.add(a); w(f"*ORIENTATION,NAME=O{int(round(a*1e6))},SYSTEM=RECTANGULAR\n{cos(a):.8f},0.,{-sin(a):.8f},0.,1.,0.")
                w(f"*SOLID SECTION,ELSET=S{i},MATERIAL=M{ma}"+(f",ORIENTATION=O{int(round(a*1e6))}" if a is not None else ""))
            su=lambda name,es,face:(w(f"*SURFACE,NAME={name},TYPE=ELEMENT"),[w(f"{e+1},S{face}") for e in es]); xm=X[El[:,:8]].mean(1)[:,0]
            su("BU",[e for e in blk[:,-1] if xm[e]<36],2); su("BD",[e for e in blk[:,0] if xm[e]<39],1); su("FL",fb_[:,0],1); su("PL",pb[:,-1],2); w("*ELSET,ELSET=BLADE"); [w(f"{e+1},") for e in range(nb) if xm[e]>18]
            w("*SURFACE INTERACTION,NAME=I1\n*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n2.E6\n*FRICTION\n.1,2.E5\n*CONTACT PAIR,INTERACTION=I1,TYPE=SURFACE TO SURFACE,ADJUST=.001\nBU,FL\nBD,PL\n*BOUNDARY\nNALL,2,2")
            for a in np.where((abs(X[:,2]-70)<1e-6)&(X[:,0]<27.01))[0]: w(f"{a+1},1,3")
            for a in np.where((abs(X[:,2]-46.5)<1e-6)&(X[:,0]<-42.9))[0]: w(f"{a+1},1")
            pn=[int(v) for x0 in(-30.,21.) for v in [pl[np.argmin(abs(X[pl[:,0,0],0]-x0)//.0001*1.+(np.arange(pl.shape[0])%2)*1e9),0,0]]]
            cl={}
            for x0 in(-30.,21.):
                e=pb[np.where(abs(np.array([xm[q_] for q_ in pb[:,0]])-x0)<3.2)[0]].ravel(); nn=np.unique(El[e][:,:8]); cl.update({int(v):cl.get(int(v),0)+2*pre*TH/WI/len(nn) for v in nn})
            end=[int(bl[-1,0,k]) for k in range(0,2*nz+1,2)]; en2=[int(bl[-1,2,k]) for k in range(0,2*nz+1,2)]; en=np.array(end+en2); c0=X[end].mean(0); aa=radians(48); tv=np.array([cos(aa),0,-sin(aa)]); nv=np.array([sin(aa),0,cos(aa)]); arm=(X[en]-c0)@nv
            for c in(None,)+tuple(NAMES):
                w("*STEP,INC=200\n*STATIC\n.1,1.,1e-6,.5\n*CLOAD,OP=NEW"); lo={k:np.array([0,0,v]) for k,v in cl.items()}
                if c:
                    r=FJ[c]; M=r["fz"]*(r["x"]-c0[0])+r["fx"]*c0[2]; Fv=np.array([r["fx"],0,r["fz"]])*TH/WI
                    for a,b in zip(en,arm): lo[int(a)]=lo.get(int(a),0)+Fv/len(en)-tv*(M*TH/WI)*b/(arm**2).sum()
                for a,v in lo.items(): [w(f"{a+1},{d},{v[d-1]:.8g}") for d in(1,3) if v[d-1]]
                w("*EL PRINT,ELSET=BLADE,GLOBAL=NO,FREQUENCY=999\nS\n*END STEP")
        r=subprocess.run(["ccx",tag],cwd=W,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS=str(J),CCX_NPROC_EQUATION_SOLVER=str(J)))
        if "*ERROR" in r.stdout or "Job finished" not in r.stdout: raise SystemExit("ccx stopped: "+r.stdout[-1500:]+r.stderr[-300:])
        S=[];
        for l in open(f+".dat"):
            if "stresses" in l: S.append([])
            else:
                v=l.split()
                if len(v)>=8: S[-1].append([float(a) for a in v[:8]])
        [os.remove(f+x) for x in(".frd",".inp",".dat") if os.path.exists(f+x)]; say(f"    {tag}: {len(X)} nodes, {len(El)} elements, {time.time()-t0:.0f} s"); out={}
        for c,q_ in zip(("preload",)+tuple(NAMES),S[-5:]):
            q_=np.array(q_); e=q_[:,0].astype(int)-1; lg=mat_[e]=="p0"; col=e//nz; sc=.5*(sx[:-1]+sx[1:]); at=lambda k:[round(float(sc[col[k]]),2),int((e[k]%nz)//m)+1]; d=dict(across=1.0)
            fa=np.where(lg,q_[:,2],0); a,b=int(fa.argmin()),int(fa.argmax()); z=int(q_[:,4].argmax()); y=int(q_[:,4].argmin()); sh=int(abs(q_[:,6]).argmax())
            out[c]=dict(fibre_pressed=round(float(fa[a])),fibre_pressed_at=at(a),fibre_pulled=round(float(fa[b])),fibre_pulled_at=at(b),peel=round(float(q_[z,4]),1),peel_at=at(z),pressed_through=round(float(q_[y,4])),pressed_through_at=at(y),between_plies=round(float(abs(q_[sh,6])),1),between_plies_at=at(sh))
        return out
    one_=os.environ.get("ROOT_ONE")          # one mesh only, for the farm: 0..4; merged afterwards
    for i,(m,p_) in enumerate(((1,PRE[0]),(2,PRE[0]),(3,PRE[0]),(2,PRE[3]),(2,PRE[2]))):
        if one_ and i!=int(one_): continue
        for c,v in once(f"root_{i}",m,p_).items(): res.setdefault(c,[]).append(dict(elements_per_ply=m,preload_N=p_,**v))
        save("root",dict(note=root.__doc__,cases=res))
    if one_: say(json.dumps(res)); return
    XC,XT=986.,2131.
    for c,v in res.items(): say(f"  root {c}: "+"; ".join(f"{k} {[q_[k] for q_ in v]} at {v[2][k+'_at']}" for k in("fibre_pressed","fibre_pulled","peel","pressed_through","between_plies")))
    g=lambda c,k:[round(100*(abs(res[c][j+1][k])/max(1e-9,abs(res[c][j][k]))-1),1) for j in(0,1)]
    ver={c:dict(pressed_once=round(XC/abs(res[c][2]["fibre_pressed"]),2),pulled_once=round(XT/res[c][2]["fibre_pulled"],2),peel_once=round(50/max(.1,res[c][2]["peel"]),2),between_plies_once=round(60/res[c][2]["between_plies"],2),change_percent={k:g(c,k) for k in("fibre_pressed","peel","between_plies")},**(dict(pressed_million=round(.6*XC/abs(res[c][2]["fibre_pressed"]),2)) if c=="toe_walking" else {})) for c in NAMES}
    say(f"  root verdict (fibres of the plies along the foot: 986 pressed, 2131 pulled, measured on the ply; peel 50 and between plies 60 MPa ASSUMED; 60 % for a million strides): {ver}"); save("root",dict(note=root.__doc__,cases=res,verdict=ver))
def pinsolid(prof,cuts):
    """a turned pin along +z: outline (radius, z; two more numbers: a circular arc round that centre leads here from the point before) and holes (x,y,z,dx,dy,dz,r)"""
    def build(g):
        o=g.model.occ; pt=[o.addPoint(a[0],0,a[1]) for a in prof]; nx=lambda q:(q+1)%len(pt); l=[o.addLine(pt[q],pt[nx(q)]) if len(prof[nx(q)])==2 else o.addCircleArc(pt[q],o.addPoint(prof[nx(q)][2],0,prof[nx(q)][3]),pt[nx(q)]) for q in range(len(pt))]; f=o.addPlaneSurface([o.addCurveLoop(l)]); v=[(3,q[1]) for q in o.revolve([(2,f)],0,0,0,0,0,1,2*pi) if q[0]==3]
        T=[]
        for c in cuts:
            t=o.addCylinder(*c[:7])
            if len(c)>7:                                                  # its far bottom corner rounded
                o.synchronize(); e=[q[1] for q in g.model.getBoundary(g.model.getBoundary([(3,t)],oriented=False),combined=False,oriented=False) if abs(g.model.occ.getCenterOfMass(1,q[1])[2]-c[2]-c[5])<1e-6 and g.model.occ.getMass(1,q[1])>6*c[6]]; o.fillet([t],e[:1],[c[7]])
            T.append((3,t))
        o.cut(v,T); o.synchronize()
    return build
DRV=dict(toe_walking=2145.,busy_step=2492.,trip=3900.)                     # force of the ankle drive, N: at the ISO cycle (balance above), largest in the mix of a 100 kg wearer (analysis/leg2/ankle.json), trip (drivejoints.py)
def forkpin():
    c=np.array([EYE[0],0.,EYE[1]]); w=np.array(TRUN)-np.array(EYE); u=np.array([w[0],0,w[1]])/np.hypot(*w); a=np.array([0,1.,0]); b=np.cross(a,u); r_=4.5
    def prep(X,F_):
        def face(lo,hi,sg,N):
            sel=lambda x,n:(abs(np.hypot((x-c)@u,(x-c)@b)-r_)<.09)&(x[:,1]>lo-.01)&(x[:,1]<hi+.01)&(abs(n[:,1])<.2); p0=N/(r_*(hi-lo)*pi/2); g=push(X,F_,sel,lambda x,n:-(n*(p0*np.maximum(0,-(n@u)*sg))[:,None])); return g*N/max(1e-9,abs(float((g@u).sum())))
        L={k:face(-4.8,4.8,1.,f)+face(-14.8,-5.2,-1.,f/2)+face(5.2,14.8,-1.,f/2) for k,f in DRV.items()}; g=L["toe_walking"]; say(f"    forkpin: left over {np.linalg.norm(g.sum(0)):.1f} N, {np.linalg.norm(np.cross(X-c,g).sum(0))/1e3:.3f} Nm, spread over the whole pin"); L={k:relief(X,v) for k,v in L.items()}
        i=lambda p:[int(np.linalg.norm(X-p,axis=1).argmin())]; A,B,G=i(c-14.8*a+b*r_),i(c+14.8*a+b*r_),i(c-14.8*a-b*r_); return [(A,1),(A,2),(A,3),(B,1),(B,3),(G,3)],L,np.minimum(np.linalg.norm(X-X[A[0]],axis=1),np.linalg.norm(X-X[B[0]],axis=1))>1.2
    run("forkpin","forkpin",(206e3,.3),SIZES["forkpin"],prep,1500.,"fork pin 9 x 34 with its bore of 4 and the cross hole of 2 for grease; the rod eye pushes over the middle 9.6, bushes hold over 9.6 each, spread evenly: that bends it more than bushes that carry on their inner edges","hard")
def trunnion():
    P=[(0,20.7),(3.7,20.7),(3.99,21.),(3.99,27.02),(4.49,27.52,4.49,27.02),(5,27.52),(5,32.6),(4.6,33),(0,33)]; cut=[(0,0,16,0,0,18,1.6),(0,0,31.4,0,0,1.7,2.9),(0,0,20.6,0,0,2.3,2.8,.5)]        # as in v2/adrive.py, trunnion_pin
    def prep(X,F_):
        L={}
        def face(r_,lo,hi,sg,N,skew=0.):
            p0=N/(r_*(hi-lo)*pi/2); zm=(lo+hi)/2; ln=hi-lo; sel=lambda x,n:(abs(np.hypot(x[:,0],x[:,1])-r_)<.09)&(x[:,2]>lo-.01)&(x[:,2]<hi+.01)&(abs(n[:,2])<.2)
            def pr(x,n): z=p0*sg*(1+12*skew*(x[:,2]-zm)/ln**2); return -(n*np.where(z>0,z*np.maximum(0,-n[:,0]),-z*np.maximum(0,n[:,0]))[:,None])
            return push(X,F_,sel,pr)
        for k,f in DRV.items(): h=f/2; L[k]=face(5.,28.,32.4,1.,h)+face(3.99,21.1,27.,-1.,h,skew=30.2-24.05)
        g=L["toe_walking"]; say(f"    trunnion: left over {np.linalg.norm(g.sum(0)):.1f} N, {np.linalg.norm(np.cross(X-[0,0,24.05],g).sum(0))/1e3:.3f} Nm, spread over the whole pin"); L={k:relief(X,v) for k,v in L.items()}
        i=lambda p:[int(np.linalg.norm(X-np.array(p,float),axis=1).argmin())]; A,B,G=i((0,3.99,21.1)),i((0,-3.99,21.1)),i((0,3.99,26.9)); return [(A,1),(A,2),(A,3),(B,1),(B,3),(G,1)],L,np.linalg.norm(X-X[A[0]],axis=1)>1.2
    run("trunnion",pinsolid(P,cut),(206e3,.3),SIZES["trunnion"],prep,1500.,"ankle drive's trunnion pin, half the drive's force on each: the frame pushes on the wide end, the housing's ear holds the thin one, the bending taken by an uneven push. The step between them has a radius of 0.5","hard")
def upper():
    """the block alone, linear: held under its four washers and, where the toe presses it, on the front of its lower face"""
    ZF=N["ZF"]; BL=N["BOLTS"]
    def prep(X,F):
        L={}
        for k in NAMES:
            b=BAL[k]; g=np.zeros_like(X)
            for y0,y1 in((-12.6,-8.3),(8.3,12.6)): g+=onbore(X,F,N["CPIN"],N["RP"]+.01,b["pin"]/2,y0,y1)
            if np.hypot(*b["fork"])>1:
                for y0,y1 in((-15.,-5.7),(5.7,15.)): g+=onbore(X,F,EYE,5.53,b["fork"]/2,y0,y1)
            L[k]=g+onbore(X,F,(0,Z0),7.51,b["shaft"],-12.6,12.6)
        f=np.unique(F[:,:6]); q=X[f]; rb=np.min([np.hypot(q[:,0]-x,q[:,1]-y) for x,y in BL],0); se=f[(rb<6.)&(abs(q[:,2]-ZF-N["FT"])<.02)]; fr=f[(q[:,0]>18)&(abs(q[:,2]-ZF)<.02)]; return [(se,1),(se,2),(se,3),(np.setdiff1d(fr,se),3)],L,X[:,2]>ZF+N["FT"]+2.5
    run("upper","block",(71e3,.33),SIZES["upper"],prep,503.,"7075-T6 block without its engraving, linear; what lies below z 72.5 is judged by the case block","al")
SIZES=dict(upper=(4.5,3.2,2.2),forkpin=(1.2,.7,.4),trunnion=(1.,.55,.3),block=(5.,3.8),shaft=(2.5,1.5,.9))
if "--quick" in sys.argv: SIZES={k:(8.,) if k=="block" else v[:1] for k,v in SIZES.items()}
if __name__=="__main__":
    for c in [q for q in sys.argv[1:] if q in("le10","block","shaft","forkpin","trunnion","upper","root")] or ("root","le10","shaft","forkpin","trunnion","upper","block"): say(c); globals()[c]()
