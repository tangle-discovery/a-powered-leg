"""Workflow check on hardware we did not design: thick glass/epoxy beams in three-point bending.
Measured data (published): Sensors 2024, 24(16), 5366, PMC11358919, CC BY 4.0. Table 1 sizes, Table 2 elastic constants,
Table 5 stiffness, Table 6 strain gauges at 170 kN; Fig 7a rig (span 1350 mm, clamp 230 mm through rubber pads); Fig 17 gauge positions (170 and 500 mm).
Usage: beam.py mesh|ccx|post   (cad env);   beam.py fem  (fem env, its own tet mesh, traction load instead of nodal, smeared supports)
CalculiX: second-order hex/brick mesh, small and large deflection. mm N MPa. Fibre along x, beam depth z."""
import sys,os,json,subprocess
import numpy as np
W=os.path.expanduser('~/.cache/structure_work/beam'); os.makedirs(W,exist_ok=True); H=os.path.dirname(os.path.abspath(__file__))
SPAN,CL,LEN,B=1350.,230.,1600.,100.
CASE={'t52':(52.,100e3),'t56':(56.,115e3),'t70':(70.,170e3)}
E1,E2,G12,G23,n12,n23=43300.,10910.,5070.,4230.,.31,.12      # paper lists nu_xz .31, nu_xy .12; the larger is used in-plane of bending
MEAS={'t52':[1054.3,1017.3],'t56':[1251.7],'t70':[2326.8,2351.6,2348.7]}
GAUGE={'SG1':((170,1),[-12347.04,-12244.74]),'SG2':((500,1),[-4166.13,-3927.65]),'SG3':((170,-1),[13101.35,13055.75]),'SG4':((500,-1),[4093.95,3828.28])}
def hand(c):
    h,F=CASE[c]; I=B*h**3/12; A=B*h; a=SPAN/2; u=CL/2
    # patch load over the clamp length: Euler-Bernoulli centre deflection, plus shear with factor 5/6
    x=np.linspace(0,a,20001); q=F/CL; M=F/2*x-np.where(x>a-u,q*(x-(a-u))**2/2,0); V=F/2-np.where(x>a-u,q*(x-(a-u)),0)
    T=lambda f:float(np.sum((f[1:]+f[:-1])/2*np.diff(x)))
    d=2*T(M*x/2)/(E1*I)+2*T(V*.5)/(5/6*G12*A)
    e={k:-s*F/2*(a-X)*h/2/(E1*I)*1e6 for k,((X,s),_) in GAUGE.items()}
    return dict(k=F/d,strain=e)
def ccx(c,nl):
    h,F=CASE[c]; xs=np.unique(np.r_[np.linspace(-LEN/2,-SPAN/2,4),np.linspace(-SPAN/2,-CL/2,29),np.linspace(-CL/2,CL/2,13),np.linspace(CL/2,SPAN/2,29),np.linspace(SPAN/2,LEN/2,4)].round(6))
    ny,nz=4,6; X=np.empty(2*len(xs)-1); X[::2]=xs; X[1::2]=(xs[1:]+xs[:-1])/2; Y=np.linspace(-B/2,B/2,2*ny+1); Z=np.linspace(-h/2,h/2,2*nz+1)
    nid={}; N=[]
    def n(i,j,k):
        if (i,j,k) not in nid: nid[(i,j,k)]=len(N)+1; N.append((X[i],Y[j],Z[k]))
        return nid[(i,j,k)]
    el=[]
    for i in range(0,len(X)-2,2):
        for j in range(0,2*ny,2):
            for k in range(0,2*nz,2):
                c8=[(0,0,0),(2,0,0),(2,2,0),(0,2,0),(0,0,2),(2,0,2),(2,2,2),(0,2,2)]; ed=[(1,0,0),(2,1,0),(1,2,0),(0,1,0),(1,0,2),(2,1,2),(1,2,2),(0,1,2),(0,0,1),(2,0,1),(2,2,1),(0,2,1)]
                el.append([n(i+a,j+b,k+d) for a,b,d in c8+ed])
    P=np.array(N); tag=c+('_nl' if nl else '_lin')
    sup=[q+1 for q in range(len(P)) if abs(abs(P[q,0])-SPAN/2)<1e-6 and abs(P[q,2])<1e-6]
    mid=[q+1 for q in range(len(P)) if abs(P[q,0])<1e-6 and abs(P[q,2])<1e-6 and abs(P[q,1])<1e-6][0]
    top=[q for q in range(len(P)) if abs(P[q,2]-h/2)<1e-6 and abs(P[q,0])<=CL/2+1e-6]
    # consistent nodal loads of a uniform pressure on 8-node faces: corners -1/12, midsides 1/3 of face force
    f=np.zeros(len(P)); idx={v:k for k,v in nid.items()}; ntop=0
    for e in el:
        fc=[e[4],e[5],e[6],e[7]]; fm=[e[12],e[13],e[14],e[15]]
        if abs(P[fc[0]-1,2]-h/2)<1e-6 and max(abs(P[q-1,0]) for q in fc)<=CL/2+1e-6:
            A=abs(P[fc[1]-1,0]-P[fc[0]-1,0])*abs(P[fc[3]-1,1]-P[fc[0]-1,1])
            for q in fc: f[q-1]-=A/12
            for q in fm: f[q-1]+=A/3
    f*=-F/f.sum()
    s='*NODE,NSET=NALL\n'+''.join(f'{i+1},{a:.6f},{b:.6f},{d:.6f}\n' for i,(a,b,d) in enumerate(P))+'*ELEMENT,TYPE=C3D20R,ELSET=EALL\n'
    for i,e in enumerate(el): r=[i+1]+e; s+=','.join(map(str,r[:11]))+',\n'+','.join(map(str,r[11:]))+'\n'
    s+=f'*MATERIAL,NAME=G\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n{E1},{E2},{E2},{n12},{n12},{n23},{G12},{G12}\n{G23}\n*SOLID SECTION,ELSET=EALL,MATERIAL=G\n*NSET,NSET=SUP\n'+',\n'.join(map(str,sup))+f'\n*NSET,NSET=MID\n{mid}\n*BOUNDARY\nSUP,3,3\nMID,1,2\n{sup[0]},2,2\n'
    s+=f'*STEP{",NLGEOM" if nl else ""}\n*STATIC\n'+('0.25,1.\n' if nl else '')+'*CLOAD\n'+''.join(f'{i+1},3,{v:.6f}\n' for i,v in enumerate(f) if v)+'*NODE FILE\nU\n*EL FILE\nE\n*NODE PRINT,NSET=MID,FREQUENCY=999\nU\n*END STEP\n'
    open(f'{W}/{tag}.inp','w').write(s); subprocess.run(['ccx',tag],cwd=W,stdout=subprocess.DEVNULL,check=True)
    U,Ee=frd(f'{W}/{tag}.frd'); g={}
    for k,((x,sg),_) in GAUGE.items():
        m=(abs(P[:,2]-sg*h/2)<1e-6)&(abs(P[:,1])<1e-6); o=np.argsort(P[m,0]); v=np.array([Ee[q+1][0] for q in np.where(m)[0]])[o]; g[k]=float(np.interp(x,P[m,0][o],v)*1e6)
    return dict(k=F/-U[mid][2],strain=g,nodes=len(P))
def frd(fn):
    U,E,cur={},{},None
    for l in open(fn):
        if l.startswith(' -4'): nm=l.split()[1]; cur=U if nm.startswith('DISP') else E if nm in('TOSTRAIN','STRAIN') else None; cur is not None and cur.clear()
        elif l.startswith(' -1') and cur is not None: cur[int(l[3:13])]=[float(l[13+12*i:25+12*i]) for i in range((len(l.rstrip())-13)//12)]
        elif l.startswith(' -3'): cur=None
    return U,E
def fem():
    import gmsh,ufl,basix.ufl
    from mpi4py import MPI; from dolfinx import fem as F_,geometry; from dolfinx.io import gmsh as gio; from dolfinx.fem.petsc import LinearProblem
    out={}
    for c,(h,F) in CASE.items():
        gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); o=gmsh.model.occ
        # split at supports and clamp edges so the mesh carries the load patch exactly
        xs=[-LEN/2,-SPAN/2-3,-SPAN/2+3,-CL/2,CL/2,SPAN/2-3,SPAN/2+3,LEN/2]
        b=[(3,o.addBox(a,-B/2,-h/2,e-a,B,h)) for a,e in zip(xs,xs[1:])]; o.fragment(b[:1],b[1:]); o.synchronize()
        gmsh.model.addPhysicalGroup(3,[v for _,v in gmsh.model.getEntities(3)],1); gmsh.option.setNumber('Mesh.MeshSizeMax',17); gmsh.option.setNumber('Mesh.MeshSizeMin',17); gmsh.model.mesh.generate(3)
        m=gio.model_to_mesh(gmsh.model,MPI.COMM_WORLD,0,gdim=3).mesh; gmsh.finalize()
        S=np.array([[1/E1,-n12/E1,-n12/E1,0,0,0],[-n12/E1,1/E2,-n23/E2,0,0,0],[-n12/E1,-n23/E2,1/E2,0,0,0],[0,0,0,1/G23,0,0],[0,0,0,0,1/G12,0],[0,0,0,0,0,1/G12]]); C=ufl.as_matrix(np.linalg.inv(S).tolist())
        V=F_.functionspace(m,('Lagrange',2,(3,))); u,v=ufl.TrialFunction(V),ufl.TestFunction(V)
        ev=lambda w:(lambda e:ufl.as_vector([e[0,0],e[1,1],e[2,2],2*e[1,2],2*e[0,2],2*e[0,1]]))(ufl.sym(ufl.grad(w)))
        x=ufl.SpatialCoordinate(m); n=ufl.FacetNormal(m)
        on=lambda k,l:ufl.conditional(ufl.lt(abs(x[0]),CL/2),1.,0.)*ufl.conditional(ufl.gt(x[2],h/2-1e-3),1.,0.)
        pad=ufl.conditional(ufl.lt(abs(abs(x[0])-SPAN/2),3),1.,0.)*ufl.conditional(ufl.lt(x[2],-h/2+1e-3),1.,0.)
        # hinge: a spring bed only 6 mm wide, so it carries almost no moment; its own sinking is subtracted below
        a=ufl.inner(C*ev(u),ev(v))*ufl.dx+1e-3*(u[0]*v[0]+u[1]*v[1])*ufl.dx+500.*pad*u[2]*v[2]*ufl.ds
        L=-F/(CL*B)*on(0,0)*v[2]*ufl.ds
        uh=LinearProblem(a,L,petsc_options_prefix='b',petsc_options={'ksp_type':'preonly','pc_type':'lu','pc_factor_mat_solver_type':'mumps'}).solve()
        W0=F_.functionspace(m,('DG',1)); ex=F_.Function(W0); ex.interpolate(F_.Expression(ufl.sym(ufl.grad(uh))[0,0],W0.element.interpolation_points))
        tree=geometry.bb_tree(m,3)
        def at(f,p):
            p=np.array([p],float); cc=geometry.compute_colliding_cells(m,geometry.compute_collisions_points(tree,p),p).links(0); return np.mean([f.eval(p[0],[q]) for q in cc],axis=0)
        sup=np.mean([at(uh,(s*SPAN/2,0,-h/2))[2] for s in (1,-1)])
        g={k:float(at(ex,(X,3.3,s*(h/2-.01)))[0]*1e6) for k,((X,s),_) in GAUGE.items()}
        out[c]=dict(k=float(F/-(at(uh,(0,0,0))[2]-sup)),strain=g,dofs=V.dofmap.index_map.size_global*3); print(c,out[c],flush=True)
    json.dump(out,open(f'{H}/fenicsx.json','w'),indent=1)
if __name__=='__main__':
    if sys.argv[1]=='fem': fem()
    else:
        r={c:dict(hand=hand(c),ccx_lin=ccx(c,0),ccx_nl=ccx(c,1)) for c in CASE}; json.dump(r,open(f'{H}/calculix.json','w'),indent=1)
        for c in r: print(c,{k:round(v['k'],1) for k,v in r[c].items()},'measured',MEAS[c])
        for k,(_,m) in GAUGE.items(): print(k,{q:round(v['strain'][k]) for q,v in r['t70'].items()},'measured',m)
