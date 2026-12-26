"""Linear elastic solve of ten-node tetrahedra that takes the matrix apart once and then answers every load. For making/knee_fe.py.
python making/fe_once.py MATRIX.npz OUT.npy is the inner step: it runs in the environment that has PETSc and MUMPS (fem). Checked against CalculiX on the same net: python making/fe_once.py --check"""
import sys,os,subprocess,numpy as np
def shapes():
    a,b=.1381966011250105,.5854101966249685; o=[]
    for x,y,z in((a,a,a),(b,a,a),(a,b,a),(a,a,b)):
        w=1-x-y-z; o.append(np.array([[1-4*w]*3,[4*x-1,0,0],[0,4*y-1,0],[0,0,4*z-1],[4*(w-x),-4*x,-4*x],[4*y,4*x,0],[-4*y,4*(w-y),-4*y],[-4*z,-4*z,4*(w-z)],[4*z,0,4*x],[0,4*z,4*y]]))
    return o,np.linalg.inv(np.full((4,4),a)+np.eye(4)*(b-a))
def solve(X,E,em,fix,loads,tmp,threads=4):
    """X nodes, E ten-node elements, em (E, nu), fix [(nodes, direction 1..3)], loads {name: force at each node} -> {name: (moves, stress xx yy zz xy yz zx averaged at the nodes)}"""
    import scipy.sparse as sp; Y,nu=em; la=Y*nu/(1+nu)/(1-2*nu); mu=Y/2/(1+nu); C=np.diag([2*mu]*3+[mu]*3); C[:3,:3]+=la; S,back=shapes(); n=len(X); m=len(E); G=[]; K=np.zeros((m,30,30))
    for D in S:
        J=np.einsum("nd,enk->ekd",D,X[E]); det=np.abs(np.linalg.det(J)); g=np.einsum("nd,edk->enk",D,np.linalg.inv(J)); B=np.zeros((m,6,30)); x,y,z=g[:,:,0],g[:,:,1],g[:,:,2]
        B[:,0,0::3]=x; B[:,1,1::3]=y; B[:,2,2::3]=z; B[:,3,0::3]=y; B[:,3,1::3]=x; B[:,4,1::3]=z; B[:,4,2::3]=y; B[:,5,0::3]=z; B[:,5,2::3]=x; G.append(B); K+=np.einsum("eqi,qr,erj,e->eij",B,C,B,det/24,optimize=True)
    d=(E[:,:,None]*3+np.arange(3)).reshape(m,30); A=sp.coo_matrix((K.ravel(),(np.repeat(d,30,1).ravel(),np.tile(d,(1,30)).ravel())),(3*n,3*n)).tocsr(); del K
    held=np.unique(np.concatenate([np.asarray(q)*3+k-1 for q,k in fix])); free=np.setdiff1d(np.arange(3*n),held); A=A[free][:,free].tocsr(); A=((A+A.T)/2).tocsr(); A.sort_indices(); N=list(loads); R=np.array([loads[k].ravel()[free] for k in N])
    f=tmp+"_m.npz"; g=tmp+"_u.npy"; np.savez(f,i=A.indptr.astype("i4"),j=A.indices.astype("i4"),v=A.data,R=R); fem=os.path.expanduser("~/shop/mamba/envs/fem/bin/python")
    env={k:v for k,v in os.environ.items() if not k.startswith(("PYTHON","CONDA"))}; env.update(OMP_NUM_THREADS=str(threads),OPENBLAS_NUM_THREADS=str(threads)); q=subprocess.run([fem,os.path.abspath(__file__),f,g],capture_output=True,text=True,env=env)
    if not os.path.exists(g): raise SystemExit("fe_once stopped: "+q.stderr[-800:])
    U=np.load(g); os.remove(f); os.remove(g); cnt=np.bincount(E.ravel(),minlength=n); o={}
    for name,u_ in zip(N,U):
        u=np.zeros(3*n); u[free]=u_; ue=u[d]; s=np.stack([np.einsum("qr,erj,ej->eq",C,B,ue,optimize=True) for B in G],1); c=np.einsum("cg,egq->ecq",back,s); mid=[(0,1),(1,2),(0,2),(0,3),(1,3),(2,3)]
        full=np.concatenate([c,np.stack([(c[:,a]+c[:,b])/2 for a,b in mid],1)],1); T=np.stack([np.bincount(E.ravel(),full[:,:,k].ravel(),n)/np.maximum(cnt,1) for k in range(6)],1); o[name]=(u.reshape(-1,3),T)
    return o
def inner(f,g):
    from petsc4py import PETSc as P; Z=np.load(f); n=len(Z["i"])-1; A=P.Mat().createAIJ((n,n),csr=(Z["i"],Z["j"],Z["v"]),comm=P.COMM_SELF); A.setOption(P.Mat.Option.SPD,True); A.assemble(); k=P.KSP().create(P.COMM_SELF); k.setOperators(A); k.setType("preonly"); c=k.getPC(); c.setType("cholesky"); c.setFactorSolverType("mumps"); k.setUp(); o=[]
    for r in Z["R"]:
        b=P.Vec().createWithArray(r.copy(),comm=P.COMM_SELF); x=b.duplicate(); k.solve(b,x); y=b.duplicate(); A.mult(x,y); e=np.linalg.norm(y.array-r)/np.linalg.norm(r); assert e<1e-6,e; o.append(x.array.copy())
    np.save(g,np.array(o))
if __name__=="__main__" and "--check" in sys.argv:
    import time; sys.argv=["x","-j","4"]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import knee_fe as Q
    X,E,F=Q.gm("crank_pin",[1.6])[0][1]; lo=X[:,1].min(); fix=[(np.nonzero(X[:,1]<lo+.01)[0],d) for d in(1,2,3)]; hi=np.nonzero(X[:,1]>X[:,1].max()-.01)[0]; L={}
    for n,d in(("sideways",0),("up",2)): g=np.zeros_like(X); g[hi,d]=1000/len(hi); L[n]=g
    a=Q.solve("t1",X,E,(210e3,.3),fix,L); t=time.time(); b=solve(X,E,(210e3,.3),fix,L,Q.A.W+"/t2"); print(len(X),"nodes",round(time.time()-t),"s")
    for n in L: print(n,"moves differ",abs(a[n][0]-b[n][0]).max()/abs(a[n][0]).max(),"stress",abs(a[n][1]-b[n][1]).max()/abs(a[n][1]).max())
elif __name__=="__main__": inner(*sys.argv[1:3])
