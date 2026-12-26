"""python analysis/leg2/field.py [--quick]     the magnetic field of both drives' motor, solved in a flat slice through our own laminations, magnets, back iron and turns; compared with the maker's sheet.
Finite elements of our own (triangles, linear, iron saturates by Newton's method); gmsh only cuts the triangles. One tooth and one pole are meshed once and copied round, and the rotor slides over the stator node by node on the
middle circle of the air gap, .1 degree a step, so that turning adds no noise of a new mesh. Torque: Maxwell's stress weighted over the whole gap (eggshell method). Writes field.json.
Sizes are those of v2/drivekit.py and v2/kdrive.py: lam2(), winding(), motor(). ASSUMED: the steel's curve (a common .35 mm sheet, textbook), magnet Br 1.29 T at 20 C and mu 1.05 (grade 42SH, common), layout of the coils (the usual one for 18 teeth and 20 poles)."""
import os; [os.environ.setdefault(k,"1") for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS")]
import sys,json,time,argparse; import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, multiprocessing as mp
from scipy.interpolate import PchipInterpolator
H_=os.path.dirname(os.path.abspath(__file__)); PI=np.pi; MU0=4e-7*PI; RM=18.025; NS,NP=18,20; ND=3600; LEN=14e-3; TURNS=18; KF=.95; BR=1.29; RAD=PI/180
BH=np.array([[0,0],[25,.2],[43,.4],[55,.6],[70,.8],[95,1.],[128,1.1],[180,1.2],[290,1.3],[600,1.4],[1450,1.5],[3200,1.6],[6200,1.7],[10800,1.8],[18500,1.9],[34000,2.0],[70000,2.12],[150000,2.26]],float)
STEEL=np.array([[0,0],[160,.4],[260,.8],[420,1.1],[700,1.3],[1500,1.5],[4000,1.68],[9000,1.85],[20000,2.02],[60000,2.2],[150000,2.36]],float)      # back iron: free cutting low carbon steel, textbook
def nu_of(tab,k):
    """reluctivity against B^2 for a stack in which the share k is iron"""
    H,B=tab.T; B=k*B+(1-k)*MU0*H; b=np.linspace(0,B[-1],600)[1:]; h=PchipInterpolator(B,H)(b); q=np.r_[0,b**2]; n=np.r_[h[0]/b[0],h/b]; top=(B[-1],H[-1])
    f=PchipInterpolator(q,n); d=f.derivative()
    def g(x):
        i=x<q[-1]; a=np.where(i,f(np.minimum(x,q[-1])),0.); e=np.where(i,d(np.minimum(x,q[-1])),0.); b=np.sqrt(np.maximum(x,1e-12)); o=(top[1]+(b-top[0])/MU0)/b; do=(1/MU0/b-(top[1]+(b-top[0])/MU0)/b**2)/2/b; return np.where(i,a,o),np.where(i,e,do)
    return g
def sector(kind,h):
    """triangles of one tooth (20 degrees) or one pole (18 degrees); the two cut edges carry the same nodes"""
    import gmsh; gmsh.initialize(); gmsh.option.setNumber("General.Terminal",0); g=gmsh.model.occ; half=(10. if kind=="s" else 9.)*RAD; r0,r1=(RM,31.) if kind=="s" else (12.5,RM); nd=ND//(NS if kind=="s" else NP)
    def poly(P): p=[g.addPoint(x,y,0) for x,y in P]; return g.addPlaneSurface([g.addCurveLoop([g.addLine(p[i],p[(i+1)%len(p)]) for i in range(len(p))])])
    P2=lambda r,a:(r*np.cos(a),r*np.sin(a))
    def ring(a,b,w): c=g.addPoint(0,0,0); p=[g.addPoint(*P2(r,s),0) for r,s in((a,-w),(b,-w),(b,w),(a,w))]; return g.addPlaneSurface([g.addCurveLoop([g.addLine(p[0],p[1]),g.addCircleArc(p[1],c,p[2]),g.addLine(p[2],p[3]),g.addCircleArc(p[3],c,p[0])])])
    W=(2,ring(r0,r1,half))
    if kind=="s":
        shoe=(2,poly([P2(18.15,a*RAD) for a in np.linspace(-8.4,8.4,25)]+[P2(18.6,8.4*RAD),(19.1,1.65),(19.1,-1.65),P2(18.6,-8.4*RAD)])); iron,_=g.fuse([shoe],[(2,poly([(18.6,-1.65),(23.1,-1.65),(23.1,1.65),(18.6,1.65)])),(2,ring(22.9,25.,half))])
        iron,_=g.cut(iron,[(2,g.addDisk(*P2(25.,s*half),0,.5,.5)) for s in(-1,1)]); T=iron+[(2,poly([(19.2,s*1.89),(22.5,s*1.89),(22.5,s*3.3),(19.2,s*3.3)][::s])) for s in(-1,1)]
    else: T=[(2,ring(15.02,16.7,half)),(2,ring(16.72,17.9,8.3*RAD))]
    g.fragment([W],T); g.remove(g.getEntities(0)); g.synchronize(); E=gmsh.model.getEntities(1); left=[]; right=[]
    for _,c in E:
        a,b=gmsh.model.getParametrizationBounds(1,c); X=np.array([gmsh.model.getValue(1,c,[a[0]+(b[0]-a[0])*u]) for u in(.0,.5,1.)]); r=np.hypot(X[:,0],X[:,1]); t=np.arctan2(X[:,1],X[:,0])
        if np.allclose(t,half,atol=1e-7): left.append((r.min(),c))
        elif np.allclose(t,-half,atol=1e-7): right.append((r.min(),c))
        elif np.allclose(r,RM,atol=1e-7): gmsh.model.mesh.setTransfiniteCurve(c,int(round((t.max()-t.min())/(2*half)*nd))+1)
    R=2*half; M=[np.cos(R),-np.sin(R),0,0,np.sin(R),np.cos(R),0,0,0,0,1,0,0,0,0,1]; gmsh.model.mesh.setPeriodic(1,[c for _,c in sorted(left)],[c for _,c in sorted(right)],M)
    s=gmsh.model.mesh.field; f=s.add("MathEval"); s.setString(f,"F",f"{2*PI*RM/ND}+{h}*abs(sqrt(x*x+y*y)-{RM})"); f2=s.add("Constant") if 0 else None; s.setAsBackgroundMesh(f)
    for o in("MeshSizeExtendFromBoundary","MeshSizeFromPoints","MeshSizeFromCurvature"): gmsh.option.setNumber("Mesh."+o,0)
    gmsh.option.setNumber("Mesh.MeshSizeMax",.7); gmsh.option.setNumber("Mesh.Algorithm",6); gmsh.model.mesh.generate(2); n,X,_=gmsh.model.mesh.getNodes(); X=X.reshape(-1,3)[:,:2]; k=np.zeros(int(n.max())+1,int); k[n.astype(int)]=np.arange(len(n)); F=k[gmsh.model.mesh.getElementsByType(2)[1].astype(int)].reshape(-1,3); gmsh.finalize(); return X,F
def region(X,F,kind):
    c=X[F].mean(1); r=np.hypot(*c.T); a=np.abs(np.arctan2(c[:,1],c[:,0])); y=np.abs(c[:,1]); o=np.zeros(len(F),int)
    if kind=="r": o[(r>15.02)&(r<16.7)]=2; o[(r>16.72)&(r<17.9)&(a<8.3*RAD)]=3; return o
    lip=18.6+(19.1-18.6*np.cos(8.4*RAD))*0; xs=18.6*np.cos(8.4*RAD); ys=18.6*np.sin(8.4*RAD); under=c[:,0]<19.1-(y-1.65)/(ys-1.65)*(19.1-xs)
    o[((r>18.15*np.cos(.35*RAD))&(a<8.4*RAD)&under&(r<19.4))|((y<1.65)&(c[:,0]>18.6)&(r<23.))]=1; o[(r>22.9)&(r<25)]=1
    for s in(-1,1): o[np.hypot(c[:,0]-25*np.cos(10*RAD),c[:,1]-s*25*np.sin(10*RAD))<.5]=0
    m=(c[:,0]>19.2)&(c[:,0]<22.5)&(y>1.89)&(y<3.3); o[m]=np.where(c[m][:,1]>0,4,5); return o
def ring_of(kind,h):
    X,F=sector(kind,h); g=region(X,F,kind); n=NS if kind=="s" else NP; Q=[]; T=[]; G=[]; K=[]
    for i in range(n): a=2*PI/n*i; Q.append(X@np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])); T.append(F+i*len(X)); G.append(g); K.append(np.full(len(F),i))
    Q=np.concatenate(Q); from scipy.spatial import cKDTree; P=cKDTree(Q).query_pairs(1e-5,output_type="ndarray"); N=len(Q); c=sp.csgraph.connected_components(sp.coo_matrix((np.ones(len(P)),(P[:,0],P[:,1])),(N,N)),directed=False)[1]; _,first=np.unique(c,return_index=True); return Q[first],c[np.concatenate(T)],np.concatenate(G),np.concatenate(K)
class Motor:
    def __init__(s,h=.16,kf=KF,br=BR,mur=1.05,back=1.):
        s.R=ring_of("r",h); s.S=ring_of("s",h); s.br=br; s.mur=mur; s.nu=[None,nu_of(BH,kf),nu_of(STEEL,back)]
        def gap(X): i=np.where(np.abs(np.hypot(*X.T)-RM)<1e-6)[0]; t=np.arctan2(X[i,1],X[i,0]); k=np.round((t+PI/NS)/(2*PI/ND)).astype(int); return i,t
        s.ir,tr=gap(s.R[0]); s.is_,ts=gap(s.S[0]); assert len(s.ir)==len(s.is_)==ND,(len(s.ir),len(s.is_)); q=lambda t:np.round((t%(2*PI))/(2*PI/ND)-.5*0,3); s.kr=np.argsort(tr); s.ks=np.argsort(ts); s.off=(np.sort(ts)[0]-np.sort(tr)[0])
        d=np.diff(np.sort(ts)); assert abs(d-2*PI/ND).max()<1e-7 and abs(np.diff(np.sort(tr))-2*PI/ND).max()<1e-7
        s.phase=np.array([(0,2,1)[i//3%3] for i in range(NS)]); s.sign=np.array([(1,-1,1)[i%3] for i in range(NS)])
    def at(s,step,I=(0,0,0),A=None):
        """rotor turned by step tenths of a degree, currents of the three phases (amperes in the lead of a star, two paths inside)"""
        th=step*2*PI/ND-0*s.off; XR=s.R[0]@np.array([[np.cos(th),np.sin(th)],[-np.sin(th),np.cos(th)]]); XS=s.S[0]; nS=len(XS); m=np.full(len(XR),-1); ang=np.arctan2(XR[s.ir,1],XR[s.ir,0]); ts=np.sort(np.arctan2(XS[s.is_,1],XS[s.is_,0])); o=s.is_[s.ks]; k=np.round((ang-ts[0])/(2*PI/ND)).astype(int)%ND; m[s.ir]=o[k]; assert np.abs(np.hypot(*(XR[s.ir]-XS[m[s.ir]]).T)).max()<1e-5
        fr=m<0; m[fr]=nS+np.arange(fr.sum()); X=np.concatenate([XS,XR[fr]])*1e-3; F=np.concatenate([s.S[1],m[s.R[1]]]); g=np.concatenate([s.S[2],s.R[2]]); kk=np.concatenate([s.S[3],s.R[3]]); N=len(X)
        P=X[F]; b=np.stack([P[:,1,1]-P[:,2,1],P[:,2,1]-P[:,0,1],P[:,0,1]-P[:,1,1]],1); c=np.stack([P[:,2,0]-P[:,1,0],P[:,0,0]-P[:,2,0],P[:,1,0]-P[:,0,0]],1); ar=(b[:,0]*c[:,1]-b[:,1]*c[:,0])/2; assert (np.abs(ar)>0).all(); sg=np.sign(ar); b=b*sg[:,None]; c=c*sg[:,None]; ar=np.abs(ar); b/=2*ar[:,None]; c/=2*ar[:,None]
        f=np.zeros(N); area=ar[(g==4)&(kk==0)].sum(); I=np.asarray(I,float)
        for side,e in((4,1.),(5,-1.)):
            w=g==side; J=e*TURNS*I[s.phase[kk[w]]]/2*s.sign[kk[w]]/area; np.add.at(f,F[w],(J*ar[w]/3)[:,None])
        w=g==3; a=kk[w]*2*PI/NP+th; M=(1-2*(kk[w]%2))*s.br/MU0/s.mur; Mx,My=M*np.cos(a),M*np.sin(a); np.add.at(f,F[w],ar[w][:,None]*(Mx[:,None]*c[w]-My[:,None]*b[w]))
        r=np.hypot(*X.T); fix=(r>30.999e-3)|(r<12.5001e-3); free=np.where(~fix)[0]; A=np.zeros(N) if A is None or len(A)!=N else A.copy(); i=np.repeat(F,3,1).ravel(); j=np.tile(F,(1,3)).ravel(); bc=b[:,:,None]*b[:,None]+c[:,:,None]*c[:,None]
        def state(A): Bx=(A[F]*c).sum(1); By=-(A[F]*b).sum(1); q=Bx**2+By**2; n=np.full(len(F),1/MU0); d=np.zeros(len(F)); n[g==3]/=s.mur; [n.__setitem__(g==z,s.nu[z](q[g==z])[0]) or d.__setitem__(g==z,s.nu[z](q[g==z])[1]) for z in(1,2)]; return Bx,By,q,n,d
        def res(A): Bx,By,q,n,d=state(A); h=np.zeros(N); np.add.at(h,F,(ar*n)[:,None]*(Bx[:,None]*c-By[:,None]*b)); return (h-f)[free],Bx,By,n,d
        z,Bx,By,n,d=res(A); ref=np.linalg.norm(f[free]); it=0
        while np.linalg.norm(z)>1e-7*ref and it<40:
            v=Bx[:,None]*c-By[:,None]*b; K=(ar*n)[:,None,None]*bc+(2*ar*d)[:,None,None]*v[:,:,None]*v[:,None]; K=sp.csc_matrix((K.ravel(),(i,j)),(N,N))[free][:,free]; x=sl.splu(K,permc_spec="MMD_AT_PLUS_A",options=dict(SymmetricMode=True)).solve(-z); t=1.
            while True:
                B=A.copy(); B[free]+=t*x; q=res(B)
                if np.linalg.norm(q[0])<np.linalg.norm(z)*(1-.1*t) or t<.02: break
                t/=2
            A=B; z,Bx,By,n,d=q; it+=1
        G=np.clip((18.13e-3-r)/.21e-3,0,1); w=g==0; gx,gy=(G[F[w]]*b[w]).sum(1),(G[F[w]]*c[w]).sum(1); cx,cy=P[w].mean(1).T; x_,y_=Bx[w],By[w]; e=(x_**2-y_**2)/2; T=-LEN/MU0*(ar[w]*(cx*(x_*y_*gx-e*gy)-cy*(e*gx+x_*y_*gy))).sum()
        lam=np.zeros(3)
        for side,e in((4,1.),(5,-1.)):
            for t in range(NS): w=(g==side)&(kk==t)&(np.arange(len(g))<len(s.S[1])); lam[s.phase[t]]+=e*s.sign[t]*TURNS*LEN*(A[F[w]].mean(1)*ar[w]).sum()/area/2        # six coils a phase, two paths of three: half the sum
        return dict(T=T,lam=lam,A=A,it=it,Bt=np.sqrt(Bx**2+By**2),g=g,k=kk,ar=ar,res=float(np.linalg.norm(z)/ref),n=N,X=X,F=F)
W=None
def job(a):
    global W
    key,h,kw,step,I,ang=a
    if W is None or W[0]!=(h,tuple(sorted(kw.items()))): W=((h,tuple(sorted(kw.items()))),Motor(h,**kw))
    th=step*2*PI/ND*10-ang; q=W[1].at(step,[-I*np.sin(th-2*PI/3*k) for k in range(3)] if I else (0,0,0)); B=q["Bt"]; g=q["g"]; w=lambda z:(lambda k,c:float(np.sort(B[g==z])[np.searchsorted(c,.95*c[-1])]))(0,np.cumsum(q["ar"][g==z][np.argsort(B[g==z])])); return dict(key=key,step=step,I=I,T=float(q["T"]),lam=q["lam"].tolist(),it=q["it"],res=q["res"],n=q["n"],iron_T=w(1),back_T=w(2))
def winding(q,ang,d=.5):
    """ohms and henries between two leads in star, from the drawn wire (v2/drivekit.py winding(): 18 turns in three layers of six) and the solved field"""
    l=0.
    for j in range(3): w=1.65+.24+d/2+j*.52*.88; h=1.75+j*.52; l+=6*(4*7.23+2*PI*np.sqrt((w*w+h*h)/2))        # two straight sides, two half ellipses
    R_=.01724*l*1e-3*3/(PI/4*d*d)/2; z=[]
    for r in q: t=r["step"]*2*PI/ND*10-ang; e=np.exp(-1j*(t-2*PI/3*np.arange(3))); z.append((np.array(r["lam"])*e).sum()*2/3)
    return dict(wire_in_one_coil_m=round(l*1e-3,3),lead_to_lead_ohm_20C=round(2*R_,4),lead_to_lead_uH_without_end_turns=round(2e6*abs(np.mean(np.imag(z)))/10.6,1),sheet_ohm=.193,sheet_uH=213)
def main():
    p=argparse.ArgumentParser(); p.add_argument("--quick",action="store_true"); p.add_argument("-j",type=int,default=int(os.environ.get("FARM_CPUS",6))); a=p.parse_args(); t0=time.time(); H=[.22] if a.quick else [.30,.20,.13]; P=mp.get_context("spawn").Pool(a.j); base={}
    q=P.map(job,[("lam",H[0],base,s,0.,0.) for s in range(0,360,30)]); L=np.array([x["lam"] for x in q]); e=np.arange(0,360,30)*2*PI/ND*10; c=(L*np.stack([np.exp(-1j*(e-2*PI/3*k)) for k in range(3)],1)).sum()*2/36; psi,ang=abs(c),-np.angle(c)
    J=[]; I_=[0.,5,10.6,20,30,42]
    for h in H: J+=[("cog",h,base,s,0.,0.) for s in range(0,21,1 if h==H[-1] or a.quick else 2)]+[("load",h,base,s,I,ang) for I in I_[1:] for s in range(0,60,10)]
    if not a.quick:
        h=H[1]
        for n,kw in(("glue gaps as drawn, .84 iron",dict(kf=.84)),("magnet 1.23 T",dict(br=1.23)),("magnet 1.35 T",dict(br=1.35)),("magnet at 100 C, 1.18 T",dict(br=1.18))): J+=[(n,h,kw,s,I,ang) for I in(10.6,42) for s in range(0,60,10)]
        J+=[("angle %+d"%d,h,base,s,42.,ang+d*RAD) for d in(-20,-10,10,20) for s in range(0,60,10)]
    R=P.map(job,J,chunksize=1); o=dict(about="flat slice, see field.py; nothing measured by us",flux_of_magnets_in_one_phase_Wb=float(psi),angle=float(ang),meshes={},sheet=dict(kT=.052,T_rated=.54,I_rated=10.6,T_peak=1.75,LTT=213e-6,source="https://www.tq-group.com/filedownloads/files/products/robodrive/extended_data-sheets/DRVA_DB-ILM-Kits_ILM50x14_Rev201.pdf"),other={})
    for h,(rr) in zip(H,[[r for r,j in zip(R,J) if j[1]==h and j[2]==base] for h in H]):
        cog=[r["T"] for r in rr if r["key"]=="cog"]; o["meshes"][str(h)]=dict(nodes=rr[0]["n"],cogging_mNm=[round(1e3*x,3) for x in cog],cogging_peak_to_peak_mNm=round(1e3*(max(cog)-min(cog)),2),load={str(I):dict(T_Nm=round(float(np.mean([r["T"] for r in rr if r["key"]=="load" and r["I"]==I])),4),ripple_Nm=round(float(np.ptp([r["T"] for r in rr if r["key"]=="load" and r["I"]==I])),4)) for I in I_[1:]},iron_T=round(max(r["iron_T"] for r in rr),2),back_iron_T=round(max(r["back_T"] for r in rr),2),worst_residual=max(r["res"] for r in rr))
    for r in R:
        if r["key"] not in("cog","load"): o["other"].setdefault(r["key"],{}).setdefault(str(r["I"]),[]).append(r["T"])
    o["other"]={k:{i:round(float(np.mean(v)),4) for i,v in d.items()} for k,d in o["other"].items()}; f=o["meshes"][str(H[-1])]["load"]; o["kT_small_Nm_per_A"]=round(f["5"]["T_Nm"]/5,5); o.update(winding(q=[r for r,j in zip(R,J) if j[0]=="load" and j[1]==H[-1] and r["I"]==10.6],ang=ang)); o["kT_from_flux"]=round(1.5*10*float(psi),5); o["seconds"]=round(time.time()-t0); json.dump(o,open(H_+"/field.json","w"),indent=1); return o
if __name__=="__main__":
    o=main(); print("nothing here is measured by us"); s=o["sheet"]
    for h,m in o["meshes"].items(): print(f"mesh {h}: {m['nodes']} nodes, cogging {m['cogging_peak_to_peak_mNm']} mNm peak to peak, iron {m['iron_T']} T, back iron {m['back_iron_T']} T, residual {m['worst_residual']:.0e}; "+", ".join(f"{I} A {v['T_Nm']} Nm" for I,v in m["load"].items()))
    print(f"torque constant {o['kT_small_Nm_per_A']} (from flux {o['kT_from_flux']}); sheet {s['kT']}: {100*(o['kT_small_Nm_per_A']/s['kT']-1):+.1f} %"); print(o["other"]); print({k:o[k] for k in("wire_in_one_coil_m","lead_to_lead_ohm_20C","sheet_ohm","lead_to_lead_uH_without_end_turns","sheet_uH")}); print(o["seconds"],"s")
