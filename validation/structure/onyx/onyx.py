"""Target 1 of ../targets.md: printed Onyx sandwich beams, three-point bending (published, PMC9865767, five specimens per group).
Solid 200 x 40 x 13.6 mm: 1.6 mm skins top, bottom and ends, 0.4 mm +-45 face layers on the two long sides, smeared core. Rollers as lines.
onyx.py ccx (cad env) | onyx.py fem (fem env). mm N MPa. Skins use the printed-ring moduli with fibre along the ring; +-45 layers by plate theory."""
import sys,os,json,subprocess,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); W=os.path.expanduser('~/.cache/structure_work/onyx'); os.makedirs(W,exist_ok=True)
B,D,TS,TF=40.,13.6,1.6,.4; F=100.
MEAS={'T45':{80:(864,91),120:(304,33),160:(136,16)},'R20':{80:(734,102),120:(263,41),160:(116,19)}}
E1,E2,G12,G23,n12,n23=2400.,1700.,190.,658.,.29,.35
CORE={'T45':(400.,419.,109.,.318),'R20':(23.,23.,45.,.476)}     # Ex Ez Gxz nuxz in the bending plane; along the width taken as solid-like through the walls
def pm45():
    q=1-n12*n12*E2/E1; Q11,Q22,Q12,Q66=E1/q,E2/q,n12*E2/q,G12; a=(Q11+Q22+2*Q12+4*Q66)/4; b=(Q11+Q22+2*Q12-4*Q66)/4; g=(Q11+Q22-2*Q12)/4; return (a*a-b*b)/a,g,b/a
def ortho(k,core):
    """Ex Ey Ez nxy nxz nyz Gxy Gxz Gyz; x span, y width, z depth"""
    if k=='skin': return (E1,E2,E2,n12,n12,n23,G12,G12,G23)
    if k=='face': E,g,n=pm45(); return (E,E2,E,.3,n,.3,190.,g,190.)
    ex,ez,g,n=CORE[core]; return (ex,max(ex,ez),ez,n*.5,n,n*.5,g,g,g)
def cell(x,y,z): return 'face' if abs(y)>B/2-TF else 'skin' if abs(z)>D/2-TS or abs(x)>100-TS else 'core'
def ccx(core,span):
    xs=np.unique(np.r_[-100,-100+TS,np.linspace(-span/2,span/2,2*(span//8)+1),100-TS,100,(-100+TS-span/2)/2,(100-TS+span/2)/2]); ys=np.array([-B/2,-B/2+TF,-10,0,10,B/2-TF,B/2]); zs=np.array([-D/2,-D/2+TS/2,-D/2+TS,-1.8,1.8,D/2-TS,D/2-TS/2,D/2]); r=lambda a:np.sort(np.r_[a,(a[1:]+a[:-1])/2])
    X,Y,Z=r(xs),r(ys),r(zs); nid={};N=[]
    def n(*k):
        if k not in nid: nid[k]=len(N)+1; N.append((X[k[0]],Y[k[1]],Z[k[2]]))
        return nid[k]
    c8=[(0,0,0),(2,0,0),(2,2,0),(0,2,0),(0,0,2),(2,0,2),(2,2,2),(0,2,2),(1,0,0),(2,1,0),(1,2,0),(0,1,0),(1,0,2),(2,1,2),(1,2,2),(0,1,2),(0,0,1),(2,0,1),(2,2,1),(0,2,1)]; el={'skin':[],'face':[],'core':[]}; q=0
    for i in range(0,len(X)-2,2):
        for j in range(0,len(Y)-2,2):
            for k in range(0,len(Z)-2,2): q+=1; el[cell(X[i+1],Y[j+1],Z[k+1])].append([q]+[n(i+a,j+b,k+c) for a,b,c in c8])
    P=np.array(N); at=lambda x,z:np.where((abs(P[:,0]-x)<1e-6)&(abs(P[:,2]-z)<1e-6))[0]; top=at(0,D/2); bot=np.r_[at(-span/2,-D/2),at(span/2,-D/2)]; o=np.argsort(P[top,1]); top=top[o]; w=np.zeros(len(top)); y=P[top,1]
    for i in range(0,len(top)-2,2): h=y[i+2]-y[i]; w[i]+=h/6; w[i+1]+=2*h/3; w[i+2]+=h/6
    s='*NODE,NSET=NALL\n'+''.join(f'{i+1},{a:.6f},{b:.6f},{c:.6f}\n' for i,(a,b,c) in enumerate(P))
    for k,e in el.items():
        s+=f'*ELEMENT,TYPE=C3D20R,ELSET={k}\n'+''.join(','.join(map(str,r[:11]))+',\n'+','.join(map(str,r[11:]))+'\n' for r in e); m=ortho(k,core)
        s+=f'*MATERIAL,NAME={k}\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n'+','.join(map(str,m[:8]))+f'\n{m[8]}\n*SOLID SECTION,ELSET={k},MATERIAL={k}\n'
    s+='*BOUNDARY\n'+''.join(f'{i+1},3,3\n' for i in bot)+f'{top[len(top)//2]+1},1,2\n{bot[0]+1},2,2\n*STEP\n*STATIC\n*CLOAD\n'+''.join(f'{i+1},3,{-F*v/B:.6f}\n' for i,v in zip(top,w))+'*NODE FILE\nU\n*END STEP\n'
    t=f'{core}_{span}'; open(f'{W}/{t}.inp','w').write(s); subprocess.run(['ccx',t],cwd=W,stdout=subprocess.DEVNULL,check=True); U={};on=False
    for l in open(f'{W}/{t}.frd'):
        if l.startswith(' -4  DISP'): on=True
        elif l.startswith(' -3'): on=False
        elif on and l.startswith(' -1'): U[int(l[3:13])]=float(l[37:49])
    return F/-float(np.sum(w*np.array([U[i+1] for i in top]))/B)
def fem():
    import ufl; from mpi4py import MPI; from dolfinx import fem as f,mesh; from dolfinx.fem.petsc import LinearProblem; out={}
    for core in CORE:
        for span in (80,120,160):
            # graded box of straight tets, twice as many layers in the skins; roller load as a narrow pressure strip
            m=mesh.create_box(MPI.COMM_WORLD,[[0,0,0],[1,1,1]],[50,6,8]); x=m.geometry.x; g=lambda v,a:np.interp(v,np.linspace(0,1,len(a)),a); x[:,0]=g(x[:,0],np.sort(np.r_[-100,-100+TS,np.linspace(-span/2-1.5,span/2+1.5,47),100-TS,100])); x[:,1]=g(x[:,1],np.array([-B/2,-B/2+TF,-10,0,10,B/2-TF,B/2])); x[:,2]=g(x[:,2],np.array([-D/2,-D/2+TS/2,-D/2+TS,-2.6,0,2.6,D/2-TS,D/2-TS/2,D/2]))
            D0=f.functionspace(m,('DG',0,(6,6))); Cf=f.Function(D0); mid=mesh.compute_midpoints(m,3,np.arange(m.topology.index_map(3).size_local,dtype=np.int32)); C={}
            for k in ('skin','face','core'):
                a,b,c,nab,nac,nbc,gab,gac,gbc=ortho(k,core); S=np.zeros((6,6)); S[:3,:3]=[[1/a,-nab/a,-nac/a],[-nab/a,1/b,-nbc/b],[-nac/a,-nbc/b,1/c]]; S[3,3],S[4,4],S[5,5]=1/gbc,1/gac,1/gab; C[k]=np.linalg.inv(S).ravel()
            Cf.x.array[:]=np.concatenate([C[cell(*p)] for p in mid]); V=f.functionspace(m,('Lagrange',2,(3,))); u,v=ufl.TrialFunction(V),ufl.TestFunction(V)
            e=lambda w:(lambda s:ufl.as_vector([s[0,0],s[1,1],s[2,2],2*s[1,2],2*s[0,2],2*s[0,1]]))(ufl.sym(ufl.grad(w))); X=ufl.SpatialCoordinate(m); r=(span+3)/46/2*1.01
            tp=ufl.conditional(ufl.And(ufl.gt(X[2],D/2-1e-6),ufl.lt(abs(X[0]),2*r)),1.,0.); bt=ufl.conditional(ufl.And(ufl.lt(X[2],-D/2+1e-6),ufl.lt(abs(abs(X[0])-span/2),2*r)),1.,0.); ds=ufl.Measure('ds',domain=m); dx=ufl.Measure('dx',domain=m); A=f.assemble_scalar(f.form(tp*ds)); Ab=f.assemble_scalar(f.form(bt*ds))
            uh=LinearProblem(ufl.inner(Cf*e(u),e(v))*dx+1.*bt*u[2]*v[2]*ds+1e-4*(u[0]*v[0]+u[1]*v[1])*dx,-F/A*tp*v[2]*ds,petsc_options_prefix='o',petsc_options={'ksp_type':'preonly','pc_type':'lu','pc_factor_mat_solver_type':'mumps'}).solve()
            d=-f.assemble_scalar(f.form(tp*uh[2]*ds))/A+f.assemble_scalar(f.form(bt*uh[2]*ds))/Ab; out[f'{core}_{span}']=float(F/d); print(core,span,round(F/d),flush=True)
    json.dump(out,open(f'{H}/fenicsx.json','w'),indent=1)
if __name__=='__main__':
    if sys.argv[1]=='fem': fem()
    else:
        o={f'{c}_{s}':ccx(c,s) for c in CORE for s in (80,120,160)}; json.dump(o,open(f'{H}/calculix.json','w'),indent=1)
        for k,v in o.items(): c,s=k.split('_'); m=MEAS[c][int(s)]; print(k,round(v),'measured',m,f'{(v/m[0]-1)*100:+.0f}%')
