"""How strong are the feet of the knee's stop arch where they stand in the two side frames? The drawn solids (V2_OUT, else ~/v2/out) with real contact, on a cut-out of the closed frame.
 python making/arch_fe.py prep  DIR            cuts the frame round the feet (z 450 to 486, x over 2, outside radius 24.5 round the knee's axis) and writes the two skins
 python making/arch_fe.py mesh  DIR HA HF      ten-node tetrahedra, about HA mm in arch and HF in frame (pytetwild)
 python making/arch_fe.py job   DIR EDGE.npz [AIR]   pairs the faces, puts on loads and the movement of the cut faces, taken from the whole-leg solve of the frame (X, U, names); AIR: a second round of all cases with that much air under the right ledge
 python making/contact.py DIR                  solves (farm)
 python making/arch_fe.py read  DIR            stresses against what the metals allow, forces in each seat; adds them to making/arch_fe.json
Feet and frame touch by pressing only, without friction. Dowels are grown on the arch and press in their holes; screws are stubs, soft along themselves as a screw of that length is, held in the frame. All seats fit without air but the front wall (.1) and the roof (.05).
Left out: friction, the screws' clamping, yielding, the jointing compound. Cases are those of analysis/leg2/frame.py. Nothing has been built or tested."""
import sys,os,json,numpy as np; from scipy.spatial import cKDTree
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.dirname(H); sys.path[:0]=[R+"/v2",R+"/analysis/leg2"]; do,W=sys.argv[1:3]; W=os.path.abspath(W); os.makedirs(W,exist_ok=True); os.environ.setdefault("FE_DIR",W)
import layout as L
SCR=[((18.4,468.4),2.5),((18.,476.5),2.)]; DOW=[(24.1,468.4),(23.6,478.)]; RD=2.5; LEDGE,REAR,FRONT,ROOF=464.4,9.,27.4,481.4      # shape C of v2/knee.py
wid=lambda c:np.array([float(L.width_at(a,b)) for a,b in np.asarray(c)[:,[0,2]]])
def onskin(x,z,s):
    e=.05; g=np.array([-(L.width_at(x+e,z)-L.width_at(x-e,z))/2/e,1.,-(L.width_at(x,z+e)-L.width_at(x,z-e))/2/e]); g/=np.linalg.norm(g); return np.array([x,s*L.width_at(x,z),z]),g*[1,s,1]
def prep():
    import manifold3d as m3; M=m3.Manifold; add=lambda l:M.batch_boolean(l,m3.OpType.Add); O=os.path.expanduser(os.environ.get("V2_OUT") or "~/v2/out")
    def solids(sec,k):
        Z=np.load(f"{O}/{sec}.npz"); p=[p for p in json.load(open(f"{R}/v2/out/{sec}.json"))["parts"] if p["id"]==k][0]; V=Z[k+":v"]; V=V/1000. if V.dtype.kind in "iu" else V
        for d in(4,3,2):
            u,i=np.unique(np.round(V,d),axis=0,return_inverse=True); f=i.reshape(-1)[Z[k+":f"]]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,2]!=f[:,0])]; q=m3.Mesh(u.astype("f4"),f.astype("u4")); q.merge(); q=M(q)
            if q.status()==m3.Error.NoError and q.volume()>0: return [q.transform(t) for t in np.array(p["T"],float).reshape(-1,3,4)]
        raise SystemExit(k+": mesh is not closed")
    def rod(p,n,r,a,b):                              # round bar along n from depth a to b (negative is inwards)
        x=np.cross(n,[0,0,1.]); x/=np.linalg.norm(x); y=np.cross(n,x); return M.cylinder(b-a,r,r,40).transform(np.c_[x,y,n,p+a*n])
    S=[(*onskin(x,z,s),r) for (x,z),r in SCR for s in(1,-1)]; dw=lambda r:[M.cylinder(12.,r,r,40).rotate((-90*s,0,0)).translate((x,s*(float(L.width_at(x,z))-14.),z)) for x,z in DOW for s in(1,-1)]
    dom=M.cube((60,120,36)).translate((2,-60,450))-M.cylinder(200,24.5,24.5,64,True).rotate((90,0,0)).translate((0,0,500))
    arch=solids("knee","stop_arch")[0]; F=add(solids("frame","frame_left")+solids("frame","frame_right"))^dom; print("arch and frame as drawn share",round((arch^F).volume(),2),"mm3")
    body=arch+add([rod(p,n,r+.6,-15.5,-6.7)^arch.hull() for p,n,r in S]); F=F+(add([rod(p,n,r+1.9,-6.6,-.9) for p,n,r in S])-arch)      # holes filled up round the stubs, which stand for screw and head
    A=add([body]+dw(RD)+[rod(p,n,r,-14.,-1.) for p,n,r in S]); F=F-add([arch]+dw(RD)+[rod(p,n,r,-7.5,-.9) for p,n,r in S]); F=add([q for q in F.decompose() if q.volume()>300]); A=max(A.decompose(),key=lambda q:q.volume())
    print("arch with dowels and stubs",round(A.volume()/1000,2),"cm3; frame round the feet",[round(q.volume()/1000,2) for q in F.decompose()])
    for n,m in(("A",A),("F",F)): g=m.simplify(.03).to_mesh(); np.savez_compressed(f"{W}/{n}_skin.npz",v=np.asarray(g.vert_properties)[:,:3],f=np.asarray(g.tri_verts))
def mesh(HA,HF):
    import pytetwild; o={}; loc=np.array([[0,1,2,4,5,6],[0,1,3,4,8,7],[0,2,3,6,9,7],[1,2,3,5,9,8]])
    for nm,h in(("A",HA),("F",HF)):
        z=np.load(f"{W}/{nm}_skin.npz"); V,f=z["v"].astype(float),z["f"].astype(np.int32); D=np.linalg.norm(np.ptp(V,axis=0)); X,T=pytetwild.tetrahedralize(V,f,edge_length_fac=h/D,epsilon=.03/D)[:2]; T=np.asarray(T).astype(int); v=np.einsum("ij,ij->i",X[T[:,1]]-X[T[:,0]],np.cross(X[T[:,2]]-X[T[:,0]],X[T[:,3]]-X[T[:,0]])); T[v<0]=T[v<0][:,[0,2,1,3]]; T=T[np.abs(v)>1e-9]
        e=np.array([(0,1),(1,2),(0,2),(0,3),(1,3),(2,3)]); P=np.sort(T[:,e].reshape(-1,2),1); U,inv=np.unique(P,axis=0,return_inverse=True); X2,T10=np.concatenate([X,X[U].mean(1)]),np.c_[T,inv.reshape(-1,6)+len(X)]
        F4=np.sort(T[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3),1); u,ix,c=np.unique(F4,axis=0,return_index=True,return_counts=True); fa=ix[c==1]; S6=T10[fa//4][np.arange(len(fa))[:,None],loc[fa%4]]; a=np.linalg.norm(np.cross(X2[S6[:,1]]-X2[S6[:,0]],X2[S6[:,2]]-X2[S6[:,0]]),axis=1)/2; ar=np.zeros(len(X2)); np.add.at(ar,S6[:,3:],a[:,None]/3)
        o.update({"X"+nm:X2,"T"+nm:T10,"T4"+nm:T,"sn"+nm:np.unique(S6[:,3:]),"ar"+nm:ar}); print(nm,len(T10),"elements",len(X2),"nodes",flush=True)
    np.savez_compressed(W+"/raw.npz",sizes=[HA,HF],**o)
def job(EDGE,AIR=0.):
    import frame as F; z=np.load(W+"/raw.npz"); XA,TA,T4A,snA,arA=[z[k+"A"] for k in("X","T","T4","sn","ar")]; XF,TF,T4F,snF,arF=[z[k+"F"] for k in("X","T","T4","sn","ar")]; nA=len(XA); X=np.r_[XA,XF]
    def near_ax(c,x,z_,r):
        k=np.zeros(len(c),bool)
        for s in(1,-1): p,n=onskin(x,z_,s); q=c-p; t=q@n; k|=(np.linalg.norm(q-np.outer(t,n),axis=1)<r)&(t>-14.2)&(t<0)
        return k
    def faces(X_,T4):
        f=np.array([[0,1,2],[0,1,3],[1,2,3],[0,2,3]]); A=T4[:,f].reshape(-1,3); k=np.sort(A,1); u,ix,c=np.unique(k,axis=0,return_index=True,return_counts=True); ix=ix[c==1]; el,fc=ix//4,ix%4; tri=A[ix]; cen=X_[tri].mean(1); n=np.cross(X_[tri[:,1]]-X_[tri[:,0]],X_[tri[:,2]]-X_[tri[:,0]]); opp=X_[T4[el]].mean(1); n*=np.sign(((cen-opp)*n).sum(1))[:,None]; a=np.linalg.norm(n,axis=1)/2; return el,fc,tri,cen,n/(2*a[:,None]),a
    eA,fA,tA,cA,nmA,aA=faces(XA,T4A); eF,fF,tF,cF,nmF,aF=faces(XF,T4F); samp=lambda X_,tri,c,nm:(np.r_[c,X_[tri[:,0]]*.6+c*.4,X_[tri[:,1]]*.6+c*.4,X_[tri[:,2]]*.6+c*.4],np.tile(nm,(4,1)))
    def touching(c,nm,P,N,d,off): D,i=cKDTree(P).query(c,k=8); g=np.abs(((c[:,None]-P[i])*N[i]).sum(2)); op=(nm[:,None]*N[i]).sum(2)<-.85; lat=np.sqrt(np.maximum(D**2-g**2,0)); return ((g<off)&op&(lat<d)).any(1)
    kA=touching(cA,nmA,*samp(XF,tF,cF,nmF),1.3,.25); kF=touching(cF,nmF,*samp(XA,tA,cA,nmA),2.2,.3); sA=np.zeros(len(cA),bool); sF=np.zeros(len(cF),bool)
    for (x,z_),r in SCR: sA|=near_ax(cA,x,z_,r+.15); sF|=near_ax(cF,x,z_,r+.3)
    fl=lambda nm:np.abs(nm[:,1])<.7; sA&=kA&fl(nmA); sF&=fl(nmF); led=lambda c,nm:(np.abs(c[:,2]-LEDGE)<.3)&(np.abs(nm[:,2])>.9)
    G={"L":led(cA,nmA)&kA}; G["R"]=kA&~sA&~G["L"]; M_={"L":led(cF,nmF)}; M_["R"]=kF&~sF&~M_["L"]
    cut=(np.abs(XF[:,2]-450)<1e-3)|(np.abs(XF[:,2]-486)<1e-3)|(np.abs(XF[:,0]-2)<1e-3)|(np.abs(np.hypot(XF[:,0],XF[:,2]-500)-24.47)<.09); surf=np.zeros(len(XF),bool); surf[snF]=True; surf[np.unique(tF)]=True; hc=np.nonzero(cut&surf)[0]
    S=np.load(EDGE); names=[str(n) for n in S["names"]]; k=(S["X"][:,2]>430)&(S["X"][:,2]<500)&(S["X"][:,0]>-8); k&=(S["left"]|S["right"]) if "left" in S.files else True; XN,UN=S["X"][k].astype(float),S["U"][:,k].astype(float); d=wid(XN)-np.abs(XN[:,1]); q=d<6.6; XN,UN=XN[q],UN[:,q]; D,I=cKDTree(XN).query(XF[hc],k=24); UE=np.zeros((len(UN),len(hc),3)); print("cut faces: nodes",len(hc),"; nearest known movement, mm, mean and worst",D[:,0].mean().round(2),D[:,0].max().round(2))
    for j,(p,ii,dd) in enumerate(zip(XF[hc],I,D)): m=np.sign(XN[ii,1])==np.sign(p[1]); ii,dd=ii[m],dd[m]; w=1/(dd+1.); A=np.c_[np.ones(len(ii)),XN[ii]-p]*w[:,None]; UE[:,j]=np.einsum("i,cid->cd",np.linalg.pinv(A,rcond=1e-2)[0]*w,UN[:,ii])
    cE=XA[T4A].mean(1); st=np.zeros(len(TA),bool); du=np.zeros(len(TA),bool); dd=wid(cE)-np.abs(cE[:,1])
    for (x,z_),r in SCR: st|=near_ax(cE,x,z_,r+.05)
    for x,z_ in DOW: du|=(np.hypot(cE[:,0]-x,cE[:,2]-z_)<RD+.02)&(dd>-.1)&(dd<14.)
    st&=dd<6.62; du&=~st; np.savez(W+"/meta.npz",st=st,du=du)
    quad=lambda l:np.r_[l*(2*l-1),4*l[0]*l[1],4*l[1]*l[2],4*l[2]*l[0]]; loc=np.array([[0,1,2,4,5,6],[0,1,3,4,8,7],[1,2,3,5,9,8],[0,2,3,6,9,7]]); six=lambda T,el,fc:T[el][np.arange(len(el))[:,None],loc[fc]]; SA,SF=six(TA,eA,fA),six(TF,eF,fF)
    def pair(ia,mf):                                 # each face of the arch: its three middle nodes set against the frame's faces
        fi=np.nonzero(mf)[0]; t=cKDTree(cF[fi]); rows=[]
        for a in ia:
            n=nmA[a]; got=[]
            for m in SA[a,3:]:
                p=XA[m]; best=None
                for f in fi[t.query_ball_point(p,4.)]:
                    if nmF[f]@n>-.8: continue
                    q=XF[SF[f,:3]]; d=(p-q[0])@nmF[f]
                    if abs(d)>.35: continue
                    v0,v1,v2=q[1]-q[0],q[2]-q[0],p-d*nmF[f]-q[0]; d00,d01,d11,d20,d21=v0@v0,v0@v1,v1@v1,v2@v0,v2@v1; de=d00*d11-d01*d01; b=(d11*d20-d01*d21)/de; c=(d00*d21-d01*d20)/de; l=np.array([1-b-c,b,c])
                    if -l.min()<.05 and (best is None or abs(d)<best[0]): l=np.clip(l,0,1); best=(abs(d),f,l/l.sum())
                if best: got.append((m,best[1],quad(best[2])))
            if len(got)>=2: rows.append((a,got))
        return rows
    ci,cj,cv,are,ga,ri=[],[],[],[],[],[]; r=0
    for k in G:
        for a,got in pair(np.nonzero(G[k])[0],M_[k]):
            n=nmA[a]; w=1/len(got); c=cA[a]
            for m,f,s_ in got:
                for d in range(3): ci+=[r]*7; cj+=[3*m+d]+[3*(nA+x)+d for x in SF[f]]; cv+=[-w*n[d]]+[w*n[d]*q for q in s_]
            are.append(aA[a]); ga.append(.05 if n[2]>.9 and abs(c[2]-ROOF)<.15 else .1 if n[0]>.9 and abs(c[0]-FRONT)<.15 else 0.); ri.append(k=="L" and c[1]<0); r+=1
    ti,tj,tv,tk=[],[],[],[]; q_=0
    for a,got in pair(np.nonzero(sA)[0],sF):
        for m,f,s_ in got:
            for d in range(3): ti+=[q_]*7; tj+=[3*m+d]+[3*(nA+x)+d for x in SF[f]]; tv+=[-1.]+list(s_); tk.append(aA[a]/len(got)*2e5); q_+=1
    print("contact faces",r,"of",sum(int(v.sum()) for v in G.values()),"area",round(sum(are)),"mm2; rows that hold the stubs",q_)
    def iso(E,n): l=E*n/(1+n)/(1-2*n); g=E/2/(1+n); D=np.diag([2*g]*3+[g]*3); D[:3,:3]+=l; return D
    c=np.diag([1/20000.,1/114000.,1/20000.]+[1/2000.]*3); c[0,1]=c[1,0]=c[0,2]=c[2,0]=-.05/20000; c[1,2]=c[2,1]=-.05/114000; Ds=np.array([iso(114000.,.32),iso(200000.,.3),np.linalg.inv(c),iso(71000.,.32)]); mat=np.r_[np.where(st,2,np.where(du,1,0)),np.full(len(TF),3)]      # titanium, steel dowels, stubs, aluminium
    C=F.cases(); keep=[q for q,n in enumerate(names) if n.startswith(("ISO I once","ISO II once","push-off","dead motor","stumble","kneeling","falling"))]; FF=[]
    for q in keep:
        Fo=np.zeros((len(X),3))
        for wh,f in F.wrench(C[names[q]]):
            if wh[0] in("archknee","wedge"): i,v=F.spread(XA,snA,arA,wh,f); assert len(i),wh; np.add.at(Fo,i,v)
        FF.append(Fo); print(names[q],": push on the arch, N",Fo.sum(0).round())
    are=np.array(are); ga=np.array(ga); ri=np.array(ri); steps=[0.]+([AIR] if AIR else [])
    np.savez_compressed(W+"/job.npz",X=X,T=np.r_[TA,TF+nA],D=Ds,mat=mat,con_i=ci,con_j=cj,con_v=cv,con_n=r,g0=np.array([ga+np.where(ri,s,0.) for s in steps]),soft=1/(are*5e4),area=are,tie_i=ti,tie_j=tj,tie_v=tv,tie_n=q_,tie_k=tk,held=hc+nA,UE=UE[keep],F=np.array(FF),names=np.array([names[q] for q in keep]),steps=steps,nA=nA)
def read():
    z=np.load(W+"/raw.npz"); m=np.load(W+"/meta.npz"); J=np.load(W+"/job.npz"); S=np.load(W+"/s.npz"); X=J["X"]; nA=int(J["nA"]); T=np.r_[z["T4A"],z["T4F"]+nA]; ce=X[T].mean(1); vol=np.abs(np.einsum("ij,ij->i",X[T[:,1]]-X[T[:,0]],np.cross(X[T[:,2]]-X[T[:,0]],X[T[:,3]]-X[T[:,0]])))/6; na=len(z["T4A"])
    metal=np.r_[~(m["st"]|m["du"]),np.zeros(len(T)-na,bool)]; plate=np.r_[np.zeros(na,bool),np.ones(len(T)-na,bool)]&(ce[:,2]>453)&(ce[:,2]<484.3)&(ce[:,0]>5)&(np.hypot(ce[:,0],ce[:,2]-500)>27.)
    ALLOW=dict(arch=(828.,895.,230.),frame=(503.,572.,None)); out={}; tree=cKDTree(ce)            # yield, strength, five million pulls from nothing; frame's life is its owner's
    n=int(J["con_n"]); i,j,v=J["con_i"],J["con_j"],J["con_v"]; a=j//3<nA; N=np.zeros((n,3)); cen=np.zeros((n,3)); w=np.zeros(n); np.add.at(N,(i[a],j[a]%3),-v[a]); np.add.at(cen,i[a],X[j[a]//3]); np.add.at(w,i[a],1); cen/=w[:,None]; dep=wid(cen)-abs(cen[:,1]); g=np.full(n,"other faces",object)
    g[(abs(N[:,2])>.9)&(cen[:,2]<465)]="ledge"; g[(abs(N[:,2])>.9)&(cen[:,2]>481)]="roof"; g[(N[:,0]<-.9)&(cen[:,0]<9.3)]="rear wall"; g[(N[:,0]>.9)&(cen[:,0]>27)]="front wall"; g[(abs(N[:,1])>.7)&(dep>5.5)]="plate"
    for q,(x,zz) in zip(("dowel below","dowel above"),DOW): g[(np.hypot(cen[:,0]-x,cen[:,2]-zz)<RD+.12)&(dep<6.7)&(abs(N[:,1])<.7)]=q
    ti,tj,tk=J["tie_i"],J["tie_j"],J["tie_k"]; ta=tj//3<nA; tn=np.zeros(len(tk),int); tn[ti[ta]]=tj[ta]//3; td=np.zeros(len(tk),int); td[ti[ta]]=tj[ta]%3
    for s in range(len(S["vm"])):
        for c,nm in enumerate(map(str,S["names"])):
            e={}; print("==",nm,"| air under the right ledge" if s else "| as drawn")
            for part,k in(("arch",metal),("frame",plate)):
                q=np.where(k,S["vm"][s,c],0); seen=[]; top=[]; sy,su,life=ALLOW[part]
                for x in np.argsort(-q)[:6000]:
                    if all(np.linalg.norm(ce[x]-p)>6 for p in seen):
                        seen.append(ce[x]); b=np.array(tree.query_ball_point(ce[x],4.)); b=b[np.argsort(-q[b])]; one=q[b[min(np.searchsorted(np.cumsum(vol[b]*k[b]),1.),len(b)-1)]]; top.append(dict(peak=round(float(q[x])),one_mm3=round(float(one)),pull=bool(S["pm"][s,c][x]>0),at=ce[x].round(1).tolist()))
                    if len(top)>=4: break
                e[part]=top; print("  ",part,"MPa peak/beyond 1 mm3:"," | ".join(f"{t['peak']}/{t['one_mm3']}{'+' if t['pull'] else '-'} at {t['at']}" for t in top))
            lam=S["lam"][s,c]; f=S["tie"][s,c].astype(float); e["N"]={}
            for sd,lab in((1,"left"),(-1,"right")):
                o={}
                for q in("ledge","rear wall","front wall","roof","plate","dowel below","dowel above","other faces"):
                    y=(cen[:,1]*sd>0)&(g==q)
                    if lam[y].sum()>1: o[q]=(-(lam[y,None]*N[y]).sum(0)).round().astype(int).tolist()
                for ((x,zz),r),q in zip(SCR,("M5","M4")): y=(X[tn][:,1]*sd>0)&(np.hypot(X[tn][:,0]-x,X[tn][:,2]-zz)<3); o[q]=np.bincount(td[y],f[y],3).round().astype(int).tolist()
                e["N"][lab]=o; print("  ",lab," | ".join(f"{q} {r}" for q,r in o.items()))
            out[nm+(", air" if s else "")]=e
    P=H+"/arch_fe.json"; D=json.load(open(P)) if os.path.exists(P) else {}; D[os.path.basename(W)]=dict(mesh_mm=z["sizes"].tolist(),elements=len(T),allow={"arch, Ti-6Al-4V":dict(yield_=828,strength=895,each_step_range=230),"frame, 7075":dict(yield_=503,strength=572)},air_mm=J["steps"].tolist(),cases=out); json.dump(D,open(P,"w"),indent=1); print("written",P)
if do=="prep": prep()
elif do=="mesh": mesh(*map(float,sys.argv[3:5]))
elif do=="job": job(sys.argv[3],*map(float,sys.argv[4:5]))
elif do=="read": read()
