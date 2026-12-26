"""The air's whole way through the leg, on a card, from the committed solids.
   python duct.py solid <work> <commit> <h mm>     every piece of every module on a grid of h: way.npz (0 air, else what the piece is)"""
import sys,os,json,numpy as np
KIND="air other frame covers plate drives ankle_motor knee_motor main_board fan foot loom battery filter guard wall".split(); KID={n:i for i,n in enumerate(KIND)}
LO0=(-104.,-66.,-24.); HI0=(84.,66.,600.); KNEE=float(os.environ.get("KNEE","0")); Z01=[float(v) for v in os.environ.get("Z01","-24,600").split(",")]; SKIP=os.environ.get("SKIP","").split(","); CLOSED=int(os.environ.get("CLOSED","0")); FREE=float(os.environ.get("FREE","0"))      # SKIP: pieces left out; CLOSED: 1 for solids that have their own gaiter and collar seals, no ideal plugs. KNEE: bent by so many degrees; Z01: only this height; FREE: above z 322 the room round the leg belongs to the model, this many mm beyond the leg on all sides and up to the grid's top (the whole knee motor)
def kind(m,i):
    if m=="boards": return "plate" if i in("plate","plate_pad","plate_seal") else "fan" if i.startswith("fan_") else "drives" if i.startswith(("n1_","big_","stage_")) else "main_board"
    if m=="covers": return "filter" if i=="inlet_filter" else "wall" if i.startswith("air_wall") else "guard" if "guard" in i or "pane" in i or i.startswith("fan_collar") else "covers"
    return dict(kdrive="knee_motor",adrive="ankle_motor",frame="frame",foot="foot",loom="loom",battery="battery").get(m,"other")
def groups(g):
    """where thigh, drive body and rod stand with the knee bent"""
    from math import atan2,sin,cos,radians,hypot,degrees
    L=g.L; T,E,ax=L.K_TRUN,L.K_EYE,L.KNEE["axis"]
    def turn(d,c): a=radians(d); q=np.array([[cos(a),0,sin(a)],[0,1,0],[-sin(a),0,cos(a)]]); o=np.array([c[0],0,c[1]]); return np.c_[q,o-q@o]
    J=turn(-KNEE,ax); e=J[:,:3]@np.array([E[0],0,E[1]])+J[:,3]; a=atan2(e[0]-T[0],e[2]-T[1]); B=turn(degrees(a-atan2(E[0]-T[0],E[1]-T[1])),T); l=hypot(e[0]-T[0],e[2]-T[1])-hypot(E[0]-T[0],E[1]-T[1]); R=B.copy(); R[:,3]+=np.array([sin(a),0,cos(a)])*l
    return dict(thigh=J,kbody=B,krod=R)
def bellows(g,G,lo,h):
    """knee bent: the gaiter as a straight skin from its bead on the drive's neck to its rim in the slot, because its folded shape is drawn for the straight knee only. Tight by assumption at both ends"""
    import importlib.util as u; q=u.spec_from_file_location("gs",g.R+"/v2/gaiter_shape.py"); m=u.module_from_spec(q); av,sys.argv=sys.argv,["x"]; q.loader.exec_module(m); sys.argv=av; rim=m.rimline(1500); rim=np.c_[rim,np.full(len(rim),m.ZS)]; n=m.neck(np.linspace(0,np.pi,1500)); M=groups(g)["kbody"]; n=n@M[:,:3].T+M[:,3]
    for t in np.linspace(-.04,1.03,240):
        P=n+(rim-n)*t
        for dz in(-.3,0.,.3):
            for sd in(1,-1): i=np.floor((P*[1,sd,1]+[0,0,dz]-lo)/h).astype(int); ok=((i>=0)&(i<G.shape)).all(1); i=i[ok]; c=G[tuple(i.T)]; G[tuple(i.T)]=np.where(c==0,KID["covers"],c)
def solid(W,rev,h):
    sys.argv=["geom",W,rev]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import geom as g
    lo=np.array(LO0); hi=np.array(HI0); lo[2],hi[2]=max(lo[2],Z01[0]),min(hi[2],Z01[1]); n=np.round((hi-lo)/h).astype(int); M=groups(g) if KNEE else {}; G=np.zeros(tuple(n),np.uint8); bad={}
    for m in g.MOD:
        Z=np.load(f"{g.R}/v2/mesh/{m}.npz")
        for p in json.load(open(f"{g.R}/v2/out/{m}.json"))["parts"]:
            i=p["id"]
            if i+":v" not in Z.files or i=="fan_rotor" or i in SKIP or KNEE and i in("gaiter","gaiter_hoop"): continue
            V0=Z[i+":v"].astype(float)/1000; F=Z[i+":f"].astype(np.int64)
            for t in np.array(p["T"],float).reshape(-1,3,4):
                V=V0@t[:,:3].T+t[:,3]
                if p["group"] in M: V=V@M[p["group"]][:,:3].T+M[p["group"]][:,3]
                V=V+(1.3e-4,2.1e-4,0); a,b=V.min(0),V.max(0); i0=np.maximum(np.floor((a-lo)/h).astype(int)-1,0); i1=np.minimum(np.ceil((b-lo)/h).astype(int)+1,n)
                if (i1<=i0).any(): continue
                s=G[i0[0]:i1[0],i0[1]:i1[1],i0[2]:i1[2]]; k=KID[kind(m,i)]; keep=s.copy(); q=g.fill(V,F,lo+i0*h,h,np.array(s.shape),s,k)[0]
                if kind(m,i)=="filter": s[keep>0]=keep[keep>0]
                if q: bad[i]=bad.get(i,0)+q
    if KNEE: bellows(g,G,lo,h)
    np.savez_compressed(f"{W}/way_{h:g}.npz",G=G,lo=lo,h=h,commit=g.COMMIT); print("commit",g.COMMIT,G.shape,"columns that do not close:",{k:v for k,v in sorted(bad.items(),key=lambda t:-t[1])[:12]})
def skin(W,rev="HEAD"):
    """every triangle of every piece as committed, in the leg's place, with its kind: skin.npz"""
    sys.argv=["geom",W,rev]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import geom as g
    P,F,K,n=[],[],[],0; a0,b0=np.array(LO0)-2,np.array(HI0)+2
    for m in g.MOD:
        Z=np.load(f"{g.R}/v2/mesh/{m}.npz")
        for p in json.load(open(f"{g.R}/v2/out/{m}.json"))["parts"]:
            i=p["id"]
            if i+":v" not in Z.files or i in("fan_rotor","inlet_filter") or i in SKIP: continue
            V0=Z[i+":v"].astype(float)/1000; f=Z[i+":f"].astype(np.int64)
            for t in np.array(p["T"],float).reshape(-1,3,4):
                V=V0@t[:,:3].T+t[:,3]+(1.3e-4,2.1e-4,0); T=V[f]; k=((T.max(1)>a0)&(T.min(1)<b0)).all(1)
                if not k.any(): continue
                u,j=np.unique(f[k],return_inverse=True); P.append(V[u].astype(np.float32)); F.append((j.reshape(-1,3)+n).astype(np.int32)); K.append(np.full(k.sum(),KID[kind(m,i)],np.uint8)); n+=len(u)
    P,F,K=np.concatenate(P),np.concatenate(F),np.concatenate(K); np.savez_compressed(f"{W}/skin.npz",v=P,f=F,k=K,commit=g.COMMIT); print("triangles",len(F),"points",len(P))
def sides(s):
    """the side frames' outer faces behind the guards as kinds of their own, 16 left, 17 right: a fourth heat (FRAME=1)"""
    t=s["v"][s["f"]]; c=t.mean(1); n=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]); a=np.linalg.norm(n,axis=1)/2; k=s["k"].copy()
    for q,i in((1,16),(-1,17)):
        m=(k==KID["frame"])&(n[:,1]*q>.6*a)&(c[:,1]*q>27)&(c[:,0]<10)&(c[:,2]>74)&(c[:,2]<430); k[m]=i; print("frame behind the guard,",("left","right")[q<0],"%.0f cm2"%(a[m].sum()/100),flush=True)
    return k
def cutter(W,lo,h):
    """how far from a cell's middle the nearest surface lies along a link: a ray on the card against the committed triangles"""
    import warp as wp; wp.init(); s=np.load(f"{W}/skin.npz"); M=wp.Mesh(points=wp.array(s["v"],dtype=wp.vec3),indices=wp.array(s["f"].ravel(),dtype=wp.int32)); K=wp.array(sides(s) if os.environ.get("FRAME") else s["k"]); O=wp.vec3(*map(float,lo)); st={}
    @wp.kernel
    def ray(m:wp.uint64,x:wp.array(dtype=wp.vec3),d:wp.vec3,L:float,K:wp.array(dtype=wp.uint8),t:wp.array(dtype=wp.float32),k:wp.array(dtype=wp.uint8)):
        i=wp.tid(); q=wp.mesh_query_ray(m,x[i],d,L); t[i]=9.0; k[i]=wp.uint8(1)
        if q.result: t[i]=q.t/L; k[i]=K[q.face]
    def cut(c,X):
        if "x" not in st: st["x"]=wp.array((np.asarray(lo,np.float32)+(X.astype(np.float32)+.5)*np.float32(h)),dtype=wp.vec3); st["t"]=wp.zeros(len(X),dtype=wp.float32); st["k"]=wp.zeros(len(X),dtype=wp.uint8)
        L=float(np.linalg.norm(c))*h; d=-np.asarray(c,float)*h/L; wp.launch(ray,dim=len(X),inputs=[M.id,st["x"],wp.vec3(*map(float,d)),L,K,st["t"],st["k"]]); return st["t"].numpy(),st["k"].numpy()
    cut.free=st.clear; return cut
def widest(d,K,air):
    """grow the seeds K through the air, always at the widest open place first; d: distance to the walls in tenths of a mm"""
    from numba import njit
    @njit(cache=True)
    def go(d,L,air,nx,ny,nz):
        head=np.full(100,-1,np.int64); nxt=np.full(L.size,-2,np.int32)
        for i in range(L.size):
            if L[i]>0: nxt[i]=head[99]; head[99]=i
        b=99
        while b>=0:
            i=head[b]
            if i<0: b-=1; continue
            head[b]=nxt[i]; z=i%nz; y=(i//nz)%ny; x=i//(ny*nz)
            for k in range(6):
                if k==0:
                    if x==0: continue
                    j=i-ny*nz
                elif k==1:
                    if x==nx-1: continue
                    j=i+ny*nz
                elif k==2:
                    if y==0: continue
                    j=i-nz
                elif k==3:
                    if y==ny-1: continue
                    j=i+nz
                elif k==4:
                    if z==0: continue
                    j=i-1
                else:
                    if z==nz-1: continue
                    j=i+1
                if not air[j] or L[j]>0: continue
                L[j]=L[i]; c=min(b,int(d[j])); nxt[j]=head[c]; head[c]=j
        return L
    return go(d.ravel(),K.ravel().copy(),air.ravel(),*K.shape).reshape(K.shape)
SEED=dict(hollow=[(-60,0,345)],plate_side=[(31,0,268)],fan_out=[(-27,43,394),(-27,-43,394),(-30,42,440),(-30,-42,440),(-12,53,334),(-12,-53,334)],ankle_side=[(-47,0,246),(-50,12,246)])
def leaks(f,least=.01):
    """the narrowest sections between room, hollow before the fans, plate side, fans' pressure side and ankle side: every air cell goes to the one it reaches by the widest way (watershed on the distance to the walls); where two meet is the narrowest place"""
    from scipy import ndimage as nd
    z=np.load(f); G,lo,h=z["G"],z["lo"],float(z["h"]); S=(G>0)&(G!=KID["filter"]); d=nd.distance_transform_edt(~S).astype(np.float32)*h; K=np.zeros(G.shape,np.int16); names=["","room"]+list(SEED); K[(d>3.5)&(nd.label(d>3.5)[0]==nd.label(d>3.5)[0][0,0,-1])]=1
    X=lo[0]+(np.arange(G.shape[0])+.5)*h; Y=lo[1]+(np.arange(G.shape[1])+.5)*h; ro=K==1
    for j,(n,P) in enumerate(SEED.items()):
        for p in P:
            i=((np.array(p)-lo)/h).astype(int); w=tuple(slice(max(a-int(6/h),0),a+int(6/h)) for a in i); q=np.unravel_index(d[w].argmax(),d[w].shape); q=tuple(q[t]+w[t].start for t in range(3))
            if ro[q]: print("OPEN:",n,p,"is one with the room by a ball of 7 mm")
            K[q]=j+2; print(n,p,"widest ball at the seed",round(2*float(d[q]),1))
    del ro; L=widest(np.minimum(d*10,99).astype(np.uint8),K.astype(np.uint8),~S); out=[]
    for a in range(1,len(names)):
        for b in range(a+1,len(names)):
            v=np.zeros(G.shape,np.uint8); N=np.zeros(3); acc=[]
            for x in range(3):
                A,B=[slice(None)]*3,[slice(None)]*3; A[x],B[x]=slice(1,None),slice(None,-1); A,B=tuple(A),tuple(B); up,dn=(L[A]==a)&(L[B]==b),(L[A]==b)&(L[B]==a); t=np.zeros(G.shape,np.int8); t[B]=up.astype(np.int8)-dn; acc.append(t); v[B]+=up|dn
            if not v.any(): continue
            C,n=nd.label(nd.binary_dilation(v>0,iterations=max(1,int(round(.5/h))))); C[v==0]=0; faces=np.bincount(C.ravel(),v.ravel(),n+1)*h*h/100; vec=np.stack([np.bincount(C.ravel(),t.ravel(),n+1) for t in acc],1)*h*h/100; ob=nd.find_objects(C)
            for q in range(1,n+1):
                if faces[q]<least: continue
                o=ob[q-1]; m=C[o]==q; w=np.argwhere(m); k=np.bincount(G[tuple(slice(max(t.start-3,0),t.stop+3) for t in o)].ravel(),minlength=16); k[0]=0; wide=float(2*np.median(d[o][m])); out.append(dict(a=names[a],b=names[b],flat_cm2=round(float(np.linalg.norm(vec[q])),3),faces_cm2=round(float(faces[q]),3),gap_mm=round(wide,2),at=(np.median(w,0)*h+[t.start*h for t in o]+lo).round(0).tolist(),box=[[float(round(t.start*h+lo[i])),float(round(t.stop*h+lo[i]))] for i,t in enumerate(o)],by=[KIND[t] for t in np.argsort(-k)[:3] if k[t]]))
    out.sort(key=lambda r:-r["faces_cm2"]); T={}
    for r in out: k=r["a"]+" - "+r["b"]; T.setdefault(k,[0,0]); T[k][0]+=r["flat_cm2"]; T[k][1]+=r["faces_cm2"]
    print("sum per pair, cm2: flat, cell faces:",{k:[round(x,2) for x in v] for k,v in T.items()}); json.dump(dict(commit=str(z["commit"]),h=h,sum=T,openings=out),open(f.replace(".npz","_leaks.json"),"w"),indent=0)
    for k in T:
        print("==",k); [print("  ",{t:v for t,v in r.items() if t not in "ab"}) for r in [r for r in out if r["a"]+" - "+r["b"]==k][:12]]
def grow(A,n,mask=None):
    from scipy import ndimage as nd; s6,s18=nd.generate_binary_structure(3,1),nd.generate_binary_structure(3,2)
    for t in range(n):
        A=nd.binary_dilation(A,s18 if t%2 else s6)
        if mask is not None: A&=mask
    return A
PLUG=((-6.5,-5.,43.,50.5,374.,416.),(-13.,-5.,43.,50.5,414.5,416.),(-13.,-11.5,43.,50.5,414.5,434.),(-48.8,-47.3,36.,44.,374.,416.))     # x, x, y, y, z, z: ideal walls from the fan collar's front out to the pane and, last, from its rear to the frame; not in the drawing of 6a0df59
def plug(S,lo,h,rear=True):
    """air cells of the ideal plugs, both sides"""
    P=np.zeros(S.shape,bool); at=lambda a,v:int(round((v-lo[a])/h))
    for x0,x1,a,b,z0,z1 in PLUG[:None if rear else 3]:
        for y0,y1 in((a,b),(-b,-a)): P[at(0,x0):max(at(0,x1),at(0,x0)+2),at(1,y0):at(1,y1),at(2,z0):max(at(2,z1),at(2,z0)+2)]=True
    return P&~S
def rooms(W):
    """on the 0.5 grid: which air is the room, which is in the leg (a ball of 8 mm tells; the knee's back at z 424 and the heel at z 52 are shut for this count only); the ideal lid; every opening between leg and room"""
    from scipy import ndimage as nd
    z=np.load(f"{W}/way_0.5.npz"); G,lo,h=z["G"],z["lo"],.5; S=(G>0)&(G!=KID["filter"]); S|=plug(S,lo,h)&(CLOSED==0); lay=lambda q:int((q-lo[2])/h); X,Y=np.meshgrid(*[lo[a]+(np.arange(G.shape[a])+.5)*h for a in(0,1)],indexing="ij")
    s=S[:,:,lay(424)]; d=nd.distance_transform_edt(~s)*h; L,_=nd.label(d>.75); lid=nd.binary_dilation(L==L[int((-58-lo[0])/h),int((0-lo[1])/h)],iterations=4)&~s
    if d[int((-58-lo[0])/h),int((0-lo[1])/h)]<.75 or CLOSED and not SKIP[0]: lid[:]=False
    s=S[:,:,lay(52)]; acc=np.logical_or.accumulate; heel=acc(s,1)&acc(s[:,::-1],1)[:,::-1]&acc(s,0)&acc(s[::-1],0)[::-1]&~s&(X<34)
    B=S.copy(); B[:,:,lay(424)-1:lay(424)+2]|=lid[:,:,None]; B[:,:,lay(52)-1:lay(52)+2]|=heel[:,:,None]; E=grow(B,7); L,_=nd.label(~E); out=L==L[0,0,-1]; del L,E; out=grow(out,8,~B)
    L,_=nd.label(~B&~out); c=np.bincount(L.ravel()); c[0]=0; ins=L==c.argmax(); up=np.zeros(ins.shape,bool); sx,sy=int((-30-lo[0])/h),int((-40-lo[1])/h)     # above the lid only the chimneys and guard ducts are the leg's; read on the right, which has no lever slot, and mirrored
    for q in range(lay(427),ins.shape[2]):
        t=ins[:,:,q]; t=t&(Y<0); e=nd.distance_transform_edt(t)*h>.8; M,_=nd.label(e); w=np.argwhere(M[sx-6:sx+7,sy-6:sy+7]>0)
        if len(w): t=nd.binary_dilation(M==M[sx-6:sx+7,sy-6:sy+7][tuple(w[0])],iterations=3)&t; up[:,:,q]=t|t[:,::-1]
    ins[:,:,lay(427):]&=up[:,:,lay(427):]; L,_=nd.label(ins); c=np.bincount(L.ravel()); c[0]=0; ins=L==c.argmax(); out=~B&~ins; print("above the lid, cm3",ins[:,:,lay(427):].sum()*h**3/1e3); print("air in the leg, cm3:",ins.sum()*h**3/1e3,"next pieces",np.sort(c)[-5:-1]*h**3/1e3,"lid cm2",lid.sum()*h*h/100,"heel cm2",heel.sum()*h*h/100); del L
    F=np.zeros(G.shape,np.uint8)
    for a in range(3):
        x,y=[slice(None)]*3,[slice(None)]*3; x[a],y[a]=slice(1,None),slice(None,-1); x,y=tuple(x),tuple(y); F[x]+=ins[x]&out[y]; F[y]+=ins[y]&out[x]
    L,n=nd.label(nd.binary_dilation(F>0,iterations=2)); L[F==0]=0; c=np.bincount(L.ravel(),F.ravel().astype(float))*h*h/100; ob=nd.find_objects(L); R=[]
    for q in np.argsort(-c):
        if q==0 or c[q]<.02: continue
        o=ob[q-1]; k=np.bincount(G[tuple(slice(max(t.start-2,0),t.stop+2) for t in o)].ravel(),minlength=16); k[0]=0; w=np.argwhere(L[o]==q); m=np.median(w,0)+[t.start for t in o]; R.append(dict(cm2=round(float(c[q]),2),at=(m*h+lo).round(0).tolist(),lo=[float(round(t.start*h+lo[a])) for a,t in enumerate(o)],hi=[float(round(t.stop*h+lo[a])) for a,t in enumerate(o)],by=[KIND[t] for t in np.argsort(-k)[:3] if k[t]]))
    np.savez_compressed(f"{W}/rooms.npz",ins=np.packbits(ins),out=np.packbits(out),shape=np.array(G.shape),lo=lo,h=h,lid=lid,heel=heel); json.dump(R,open(f"{W}/openings.json","w"),indent=0); print("openings, cm2 (grid steps overstate slanting ones up to 1.7 times)"); [print(r) for r in R[:40]]
FAN=(-27.,30.,394.5); LID=20; RHO,NU,AL,CP=1.13,1.7e-5,1.7e-5/.71,1007.
def shut_top(k,X,Y,Z,s):
    """shuts one side's chimney and guard duct against the room, above z 333, at the smallest cut; returns the cut in cell faces. The way down behind the guard is no part of it"""
    from scipy import ndimage as nd; from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import maximum_flow,breadth_first_order
    x,y,z=X[:,None,None],Y[None,:,None]*s,Z[None,None]; air=(k==0)&~((np.abs(x-FAN[0])<21)&(np.abs(z-FAN[2])<21)&(y>24)&(y<37))&(y>16); out=nd.binary_dilation(k==255,np.ones((3,3,3)))&air; g_=((k==KID["guard"])|(k==KID["covers"]))&(y>51.5); under=np.zeros(k.shape,bool); t_=g_.copy(); sg=1 if Y[1]*s>Y[0]*s else -1
    for j_ in range(7): t_=np.roll(t_,-sg,1)&air; under|=t_          # air straight under the guard, up to the next solid
    src=((x>-46)&(x<-14)&(y>38)&(y<47)&(z>418)&(z<450)|(x>-50)&(x<10)&(y>49)&(y<57)&(z>334)&(z<425)&under)&air; far=nd.binary_dilation(k==255,iterations=3); src&=~far
    print("start cells",int(src.sum()),flush=True); I=np.zeros(k.shape,np.int32); m=air&~src&~out; n=int(m.sum()); I[m]=np.arange(1,n+1); I[src]=n+1; I[out]=n+2; P,Q=[],[]
    for a in range(3):
        u=np.moveaxis(I,a,0); p,q=u[:-1].ravel(),u[1:].ravel(); e=(p>0)&(q>0)&(p!=q); P+=[p[e],q[e]]; Q+=[q[e],p[e]]
    P,Q=np.concatenate(P),np.concatenate(Q); M=coo_matrix((np.ones(len(P),np.int32),(P,Q)),(n+3,n+3)).tocsr(); r=maximum_flow(M,n+1,n+2,method="dinic"); R=(M-r.flow).tocsr(); R.data=(R.data>0).astype(np.int32); R.eliminate_zeros(); B=np.zeros(n+3,bool); B[breadth_first_order(R,n+1,return_predecessors=False)]=1; near=(I>0)&B[I]; cut_=nd.binary_dilation(near,np.ones((3,3,3)))&~near&(k==0)&air; k[cut_]=LID; e=np.argwhere(cut_); c=np.c_[X[e[:,0]],Y[e[:,1]],Z[e[:,2]]]; u_,t_=np.unique(np.round(c/12)*12,axis=0,return_counts=True); print("   lid cells by place:",[(q.tolist(),int(t)) for q,t in sorted(zip(u_,t_),key=lambda t:-t[1])[:14]],flush=True); return r.flow_value
def run(W,case,h,sec=1.0,start=0.,vtop=6.,ul=.1):
    """case: A or N as drawn, B ideal lid at z 424 and the fan collars closed to panes and frame, R the same with the collars' rear gap as drawn, C, D the lid with holes of 0.4 and 1 cm2, H the lid with the left fan as an open hole. 1.0 l/s is held first, then the fans run at full speed on the unlucky (0.7) and the quoted curve
    ul, the lattice speed that stands for vtop: 0.1 squeezes the solver's air by some 7 % across the fans, 0.05 by under 3 %. KNOWN LIMIT, 24 Dec: 0.025 on 0.7 mm does not hold (job air-Wq: flows 38 to 48 % from closing, about 1000 cells reset at each reading). Do not try it again; go finer instead of slower"""
    if ul*.7/h<.049: sys.exit(f"lattice speed {ul} on {h} mm: known not to hold below 0.05 on 0.7 mm (see run). Use a finer mesh")
    import time,net; from scipy import ndimage as nd
    z=np.load(f"{W}/way_{h:g}.npz"); G,lo=z["G"],z["lo"].astype(float); pad=max(0,int(np.ceil((FREE-15)/h))) if FREE else 0
    if pad: G=np.pad(G,((pad,pad),(pad,pad),(0,0))); lo=lo-np.array([pad*h,pad*h,0.])
    r=np.load(f"{W}/rooms.npz"); sh=tuple(r["shape"]); ins=np.unpackbits(r["ins"],count=int(np.prod(sh))).reshape(sh).astype(bool); ax=[lo[a]+(np.arange(G.shape[a])+.5)*h for a in range(3)]; m=[np.clip(((ax[a]-r["lo"][a])/.5).astype(int),0,sh[a]-1) for a in range(3)]
    near=nd.binary_dilation(ins,iterations=8); far=nd.binary_dilation(ins,iterations=30); zz=r["lo"][2]+(np.arange(sh[2])+.5)*.5; near|=far&((zz<75)|((zz>135)&(zz<162))|(zz>322)&(zz<485))[None,None]; near[:,:,(zz>75)&(zz<135)]&=True
    near=near[np.ix_(*m)]
    if FREE:
        for a in(0,1): t=(ax[a]>(-76-FREE,-58-FREE)[a])&(ax[a]<(48+FREE,58+FREE)[a]); inbox=t if a==0 else inbox[:,None]&t[None]
        near[:,:,ax[2]>322]|=inbox[:,:,None]; near[[0,-1]]=False; near[:,[0,-1]]=False; near[:,:,[0,-1]]=False
    rf=np.hypot((ax[0]-FAN[0])[:,None],(ax[2]-FAN[2])[None]); sq=(np.abs(ax[0]-FAN[0])<20.6)[:,None]&(np.abs(ax[2]-FAN[2])<20.6)[None]        # the turning hub is no part of the solids, and screws fill the fan's corner holes: both shut here, else the air circles inside the fan
    for sd in(1,-1):
        for j in np.where((sd*ax[1]>23.4)&(sd*ax[1]<36.5))[0]: G[:,j][(G[:,j]==0)&((rf<=10.2)|(rf>=19.2)&sq)]=KID["fan"]
    S=(G>0)&(G!=KID["filter"]); keep=near&~S; lab,_=nd.label(keep); c=np.bincount(lab.ravel()); c[0]=0; keep=lab==c.argmax(); del lab
    kind=np.where(keep,0,np.where(S,G,255)).astype(np.uint8); hole=0.
    if case not in "AN" and case[0]!="W":
        lid=r["lid"][np.ix_(m[0],m[1])]; q=np.argwhere(lid)
        if case in "CD" and case!="H":
            A=dict(C=40.,D=100.)[case]; e=nd.distance_transform_edt(lid)*h; ring=np.argwhere((e>3)&(e<4)); cen=q.mean(0); an=np.arctan2(*(ring-cen).T); cut=np.zeros(lid.shape,bool); n=int(round((A/8)**.5/h))
            for t in range(8): p=ring[np.abs((an-(t+.5)*np.pi/4+np.pi+np.pi)%(2*np.pi)-np.pi).argmin()]; cut[p[0]-n//2:p[0]-n//2+n,p[1]-n//2:p[1]-n//2+n]=True
            cut&=lid; hole=float(cut.sum()*h*h/100); lid=lid&~cut
        kind[plug(S,lo,h,case!="R")&(kind==0)&(CLOSED==0)]=LID
        a,b=int((423.5-lo[2])/h),int((424.7-lo[2])/h)+1; b=max(b,a+2); s=kind[:,:,a:b]; s[(lid[:,:,None])&(s==0)]=LID
    Y,X,Z=np.meshgrid(ax[1],ax[0],ax[2]) if False else (None,)*3; zone=np.zeros(G.shape,np.uint8); zone[(G==KID["filter"])]=200; rr=((ax[0]-FAN[0])**2)[:,None]+((ax[2]-FAN[2])**2)[None]; disc=(rr<19.2**2)&(rr>10.2**2)
    for i,sd in enumerate((1,-1)): j=np.where((sd*ax[1]>26)&(sd*ax[1]<36))[0]; zone[:,j]=np.where(disc[:,None],i+1,zone[:,j])
    if case[0]=="W":      # walls of the fixed duct (duct_wall.npz of dwall.py); behind them the drive's space is room; W0 tight, W 0.2 cm2 of holes, W4 0.4
        w=np.load(f"{W}/duct_wall.npz"); ws=tuple(w["shape"]); un=lambda k:np.unpackbits(w[k],count=int(np.prod(ws))).reshape(ws).astype(bool); M=[np.floor((ax[a]-w["lo"][a])/.5).astype(int) for a in range(3)]; ok=np.ix_(*[(M[a]>=0)&(M[a]<ws[a]) for a in range(3)]); ij=np.ix_(*[M[a][(M[a]>=0)&(M[a]<ws[a])] for a in range(3)]); D,Rr,Lp=[np.zeros(G.shape,bool) for _ in range(3)]; D[ok]=un("air")[ij]; chim=((ax[0]>-47.5)&(ax[0]<-11.4))[:,None,None]&(np.abs(ax[1])>35)[None,:,None]&(ax[2]>414.5)[None,None]; D&=~chim; Rr[ok]=un("rest")[ij]; Lp[ok]=un("lip")[ij]
        kind[Lp&(kind==0)]=LID; D&=kind==0; Rr&=~D&(kind==0); skin_=Rr&nd.binary_dilation((kind==0)&~Rr,np.ones((3,3,3))); kind[Rr]=255; D&=kind==0; o_=(kind==0)&~D; mouth=((ax[0]>21)[:,None,None]&(ax[2]<252)[None,None])|(sq[:,None]&(np.abs(ax[1])>20)[None,:,None]&(np.abs(ax[1])<50)[None,:,None]); lb,_=nd.label(o_); far_=nd.binary_dilation(kind==255)|chim|((ax[0]<14)[:,None,None]&(np.abs(ax[1])<33)[None,:,None]&((ax[2]>241)&(ax[2]<246))[None,None]); bad=np.zeros(lb.max()+1,bool); bad[np.unique(lb[far_&o_])]=True; bad[0]=False; top=nd.binary_dilation(D,np.ones((3,3,3)))&o_&bad[lb]&~mouth; print("duct faces shut in the grid: %.1f cm2 of cells"%(top.sum()*h*h/100),flush=True); kind[top]=LID; del lb,o_,far_; P_=((ax[0]>18)&(ax[0]<25.5))[:,None,None]&(np.abs(ax[1])<30)[None,:,None]&((ax[2]>164)&(ax[2]<171.5))[None,None]&(G!=KID["filter"])&(kind==0); kind[P_]=LID; A_={"W0":0.,"W":20.,"W4":40.}[case.split("S")[0]]
        if "S" in case:      # the knee's top shut: a wall from the chimney's rear wall (straight ends measured on 3740dbd) to the guard's rear edge, and a roof from chimney to guard, both ideal
            c3=int((333-lo[2])/h); c4=min(kind.shape[2],int((500-lo[2])/h)); xs,ys=[np.flatnonzero((ax[a]>(-92,-74)[a])&(ax[a]<(64,74)[a])) for a in(0,1)]; pl=(slice(xs[0],xs[-1]+1),slice(ys[0],ys[-1]+1),slice(c3,c4)); sub=kind[pl].copy()
            if FREE:
                for q_ in((slice(0,2),),(slice(-2,None),),(slice(None),slice(0,2)),(slice(None),slice(-2,None)),(slice(None),slice(None),slice(-2,None))): sub[q_][sub[q_]==0]=255
            old=sub.copy(); print("knee's top: cm2 shut at the narrowest places, left and right:",[round(shut_top(sub,ax[0][pl[0]],ax[1][pl[1]],ax[2][pl[2]],s_)*h*h/100,2) for s_ in(1,-1)],flush=True); kind[pl][(sub==LID)&(old!=LID)]=LID
            want=float(case.split("S")[1] or 0)
            if want:
                for s_ in(1,-1):      # the hole: a slot 4.2 wide behind the chimney at mid height, as tall as the area asks
                    b_=((ax[0]>-58)&(ax[0]<-44))[:,None,None]&((ax[1]*s_>32)&(ax[1]*s_<42))[None,:,None]&(np.abs(ax[2]-438)<want/2/4.2)[None,None]; kind[b_&(kind==LID)]=0
        e=np.argwhere(skin_); kind[skin_]=LID
        if A_:
            x=lo+(e+.5)*h; q=(A_/8)**.5; nn=0
            for p in [e[np.argmin(((x-np.array(p))**2).sum(1))] for s_ in(1,-1) for p in((5,s_*12,262),(-8,s_*26,300),(-20,s_*19,345),(-45,s_*19,372))]:
                x_=lo+(p+.5)*h; m_=skin_&(np.abs(ax[0]-x_[0])<max(q/2,h))[:,None,None]&(np.abs(ax[1]-x_[1])<max(q/2,h))[None,:,None]&(np.abs(ax[2]-x_[2])<q/2+.01)[None,None]; kind[m_]=0; nn+=float(min(m_.any(0).sum()+0,9**9) if m_.any(0).sum()>m_.any(1).sum() else m_.any(1).sum())
            hole=nn*h*h/100
        lab,_=nd.label(kind==0); c_=np.bincount(lab.ravel()); c_[0]=0; kind[(lab>0)&(lab!=c_.argmax())]=LID; del lab,D,Rr,Lp,skin_
    dt=ul*h*1e-3/vtop; C=h*1e-3/dt; thick=np.array([len(np.where((sd*ax[1]>26)&(sd*ax[1]<36))[0]) for sd in(1,-1)]); A=net.Net(kind,NU*dt/(h*1e-3)**2,AL*dt/(h*1e-3)**2,[{KID["plate"]:1.},{KID["ankle_motor"]:1.},{KID["knee_motor"]:1.}]+([{16:1.,17:1.}] if os.environ.get("FRAME") else []),zone=zone,axis=[(0,1,0),(0,-1,0)],cut=cutter(W,lo,h),drag=8.33/(2.6*.0098)*dt/RHO)
    area=[float((zone[A.air]==i+1).sum()/thick[i]*h*h*1e-6) for i in range(2)]; head=dict(case=case,h=h,cells=A.n,room_cells=A.border,thin_sheet_links=A.thin,hole_cm2=round(hole,2),dt=dt,fan_disc_cm2=[round(a*1e4,2) for a in area]); print(json.dumps(head),flush=True)
    if start: o=np.load(f"{W}/{case}_{start:g}.npz"); g=np.zeros(tuple(o["shape"]),np.int32)-1; g.ravel()[o["idx"]]=np.arange(len(o["idx"])); ix=np.argwhere(A.air); p=((ix+.5)*h/float(o["h"])).astype(int); p=np.minimum(p,np.array(g.shape)-1); j=g[tuple(p.T)]; U=np.where(j[:,None]>=0,o["u"][j],0).astype(np.float32); A.begin(np.c_[U[:,:3]/C,U[:,3]/(RHO*C*C)*3],np.pad(np.where(j>=0,o["T"][:,j],0),((0,A.H-len(o["T"])),(0,0)))); del g,ix,p,j,U
    every=max(50,int(.002/dt)); dp=np.full(2,60. if start else 40.); on=np.array([0. if case=="H" else 1.,1.]); res={}; t0=time.time(); TRIES=int(os.environ.get("TRIES",2))
    def stretch(T,law,mean):
        nonlocal dp
        n=int(T/dt/every); A.clear(); H=[]
        for i in range(n):
            A.dp.assign((dp*on/(RHO*C*C)/thick).astype(np.float32)); q,v=A.go(every,add=20 if i>=n*(1-mean) else 0); Q=v*C*np.array(area)*1e3
            if not np.isfinite(Q).all(): print("BLEW UP",A.t*dt,flush=True); sys.exit(1)
            if dp.max()>2000 or np.abs(Q).max()>8: print("RAN AWAY: this duct does not let the flow through, or the solver has lost it",Q,dp,flush=True); sys.exit(1)
            if law=="hold": tot=Q.sum(); dp=dp*np.clip((1./max(tot,.05))**.12,.93,1.07)
            else: dp=.8*dp+.2*law*192.*(1-np.clip(Q,0,6)/6.)
            wk=q*RHO*CP*(h*1e-3)**3/dt; np.isfinite(q).all() or (print("HEAT BLEW UP",A.t*dt,flush=True),sys.exit(1)); H.append([A.t*dt,*Q,*dp,wk[0,KID["plate"]],wk[1,KID["ankle_motor"]],wk[2,KID["knee_motor"]],*([wk[3,16],wk[3,17]] if os.environ.get("FRAME") else [])])
            if i%25==0: print(" ".join("%.4g"%x for x in H[-1]),"cells put back: air %d heat %d"%tuple(A.saved),round((time.time()-t0)/60,1),"min",flush=True)
        return np.array(H)
    cols="s Q_left Q_right dp_left dp_right plate_W_K ankle_can_W_K knee_can_W_K".split()+(["frame_left_W_K","frame_right_W_K"] if os.environ.get("FRAME") else [])
    for nm,T,law,mean in(("1.0 l/s",sec,"hold",.4),("unlucky curve",sec*.35,.7,.5),("quoted curve",sec*.35,1.,.5))[:1 if os.environ.get("HOLD") else 3]:
        for go_ in range(TRIES):      # on until what enters and what leaves agree within 2 %, TRIES times the first time at most
            H=stretch(T,law,mean); L=H[int(len(H)*(1-mean)):]; res[nm]={k:[round(float(L[:,i].mean()),4),round(float(L[:,i].std()),4)] for i,k in enumerate(cols) if i}; res[nm]["cells_put_back"]=A.saved.tolist(); res[nm]["halves_dp"]=[round(float(x[:,3:5].mean()),2) for x in np.array_split(L,2)]; print(nm,json.dumps(res[nm]),flush=True)
            F,T_=A.field(); sfx={"hold":"",.7:"_unlucky",1.:"_quoted"}[law]; np.savez(f"{W}/{case}_{h:g}{sfx}.npz",idx=np.flatnonzero(A.air).astype(np.int32),shape=np.array(G.shape),lo=lo,h=h,C=C,thick=thick,u=np.c_[F[:,:3]*C,F[:,3]*RHO*C*C/3].astype(np.float32),T=T_.astype(np.float32),zone=zone[A.air],series=H); res[nm]["flow"]=close(f"{W}/{case}_{h:g}{sfx}.npz",W); res[nm]["guards"]=guards(f"{W}/{case}_{h:g}{sfx}.npz"); res[nm]["regions"]=regions(f"{W}/{case}_{h:g}{sfx}.npz")
            if res[nm]["flow"]["closes"]: break
            print(f"{nm}: does not close after stretch {go_+1} of {TRIES}",flush=True)
        else: print(f"{h:g} mm ends here: it does not close, the other fans' curves would be for nothing",flush=True); break
    json.dump({**head,"cases":res},open(f"{W}/{case}_{h:g}.json","w"))
def close(f,W):
    """standing line of every run: the space before the fans, from the section z 300 up to the middle plane of each fan, as one box. What enters it from below, from the room and what leaves by each fan must add up to nothing; over 2 % off no number of the run is used. Counted as mass, given as litres at the room's density: the solver's air is springier than real air"""
    from scipy import ndimage as nd
    o=np.load(f); sh=tuple(o["shape"]); h=float(o["h"]); lo=o["lo"]; r=np.load(f"{W}/rooms.npz"); rs=tuple(r["shape"]); m=[np.clip(((lo[a]+(np.arange(sh[a])+.5)*h-r["lo"][a])/.5).astype(int),0,rs[a]-1) for a in range(3)]; ins=np.unpackbits(r["ins"],count=int(np.prod(rs))).reshape(rs).astype(bool)[np.ix_(*m)]
    U=np.zeros((int(np.prod(sh)),3),np.float32); C_=float(o["C"]) if "C" in o.files else 60.; dens=1+o["u"][:,3]/(RHO*C_*C_/3); U[o["idx"]]=o["u"][:,:3]*dens[:,None]; U=U.reshape(sh+(3,)); air=np.zeros(int(np.prod(sh)),bool); air[o["idx"]]=1; air=air.reshape(sh); at=lambda a,v:int((v-lo[a])/h); x,z=[lo[a]+(np.arange(sh[a])+.5)*h for a in(0,2)]; hs=(np.abs(x-FAN[0])<20.6)[:,None]&(np.abs(z-FAN[2])<20.6)[None]; k3=at(2,300); reg=air&ins; reg[:,:,:k3]=False; fan={}
    for n,sd in(("left",1),("right",-1)): j=at(1,sd*31); fan[n]=(j,sd); reg[:,j]&=~hs
    if os.path.exists(f"{W}/duct_wall.npz"):
        w=np.load(f"{W}/duct_wall.npz"); ws=tuple(w["shape"]); D=np.unpackbits(w["air"],count=int(np.prod(ws))).reshape(ws).astype(bool); M=[np.floor((lo[a]+(np.arange(sh[a])+.5)*h-w["lo"][a])/.5).astype(int) for a in range(3)]; ok=[(M[a]>=0)&(M[a]<ws[a]) for a in range(3)]; V=np.zeros(sh,bool); V[np.ix_(*ok)]=D[np.ix_(*[M[a][ok[a]] for a in range(3)])]; V&=air; V[:,:,:k3]=False; V[np.ix_((x>-47.5)&(x<-11.4),np.abs(lo[1]+(np.arange(sh[1])+.5)*h)>35,z>414.5)]=False; fan={n:(None,sd) for n,(_,sd) in fan.items()}
    else: L,_=nd.label(reg); s=SEED["hollow"][0]; V=L==L[at(0,s[0]),at(1,s[1]),at(2,s[2])]; del L
    R=dict(up_through_z300=0.,room=0.,room_in=0.,left=0.,right=0.); g=h*h*1e-3; spots=[]
    for a in range(3):
        for sd in(1,-1):
            N=np.roll(air,-sd,a); e=V&N&~np.roll(V,-sd,a); p=np.argwhere(e); q=p.copy(); q[:,a]+=sd; v=-.5*sd*(U[tuple(p.T)][:,a]+U[tuple(q.T)][:,a])*g
            low=(a==2)&(sd<0)&(p[:,2]==k3); fl={n:(a==1)&((q[:,1]==j) if j is not None else (sd==t))&hs[p[:,0],p[:,2]]&((lo[1]+(q[:,1]+.5)*h)*t>20) for n,(j,t) in fan.items()}; rest=~low&~fl["left"]&~fl["right"]; spots.append(np.c_[(lo+(p[rest]+.5)*h),v[rest]])
            R["up_through_z300"]+=v[low].sum(); R["room"]+=v[rest].sum(); R["room_in"]+=v[rest&(v>0)].sum(); [R.__setitem__(n,R[n]-v[fl[n]].sum()) for n in fan]
    S_=np.concatenate(spots); b=np.round(S_[:,:3]/12).astype(int); u_,inv=np.unique(b,axis=0,return_inverse=True); t_=np.bincount(inv.ravel(),S_[:,3]); print("largest ways in or out beside inlet and fans, l/s at x y z:",[(round(float(t_[k]),3),(u_[k]*12).tolist()) for k in np.argsort(-np.abs(t_))[:8]])
    F=R["left"]+R["right"]; ij=np.array(np.unravel_index(o["idx"],sh)); w=o["zone"]==KID["filter"]*0+200; R["foam"]=o["u"][w,2].sum()*g/max(1,len(np.unique(ij[2][w]))); d={i+1:float((o["zone"]==i+1).sum()) for i in range(2)}; f_=[1.,1.] if "thick" in o.files else [14/15,1.]; sr=o["series"]; R["disc_says"]=float((sr[int(len(sr)*.6):,1:3]*np.array(f_)).sum(1).mean());       # the solver's own reading is mass already; files without "thick": the left fan, 15 cells deep, was read and driven as if it were 14
    R["solver_air_squeezed_percent"]=100*float(dens.max()-dens.min())
    k=at(2,245); q=U[at(0,24):at(0,42),at(1,-33):at(1,33),k,2]; R["past_plate_z245"]=q.sum()*g; R["off_percent"]=100*(R["up_through_z300"]+R["room"]-F)/F; R["disc_off_percent"]=100*(R["disc_says"]-F)/F; R={k:round(float(v),3) for k,v in R.items()}; R["closes"]=abs(R["off_percent"])<2 and abs(R["disc_off_percent"])<2; print("flow l/s",json.dumps(R),flush=True); return R
def levels(f,axis=2,step=10.,least=.03):
    """every separate passage in the sections across one axis: flow l/s, open area, mean pressure (static, by flow), total pressure, temperature of the plate's heat (plate 1, room 0)"""
    from scipy import ndimage as nd
    o=np.load(f); sh=tuple(o["shape"]); h=float(o["h"]); lo=o["lo"]; U=np.zeros((int(np.prod(sh)),6),np.float32); U[o["idx"],:4]=o["u"]; U[o["idx"],4]=o["T"][0]; U[o["idx"],5]=1; U=U.reshape(sh+(6,)); R=[]
    for q in np.arange(lo[axis]+step,lo[axis]+sh[axis]*h-step/2,step):
        q=round(q/step)*step; s=np.take(U,int((q-lo[axis])/h),axis); L,n=nd.label(s[...,5]>0); a=[b for b in range(3) if b!=axis]; Q=np.bincount(L.ravel(),(s[...,axis]*s[...,5]).ravel())*h*h*1e-3
        for k in np.argsort(-np.abs(Q)):
            if k==0 or abs(Q[k])<least: continue
            m=L==k; v=s[m]; w=v[:,axis]; W_=np.abs(w); p=(v[:,3]*W_).sum()/W_.sum(); t=p+.5*RHO*((v[:,:3]**2).sum(1)*W_).sum()/W_.sum(); x=np.argwhere(m); R.append(dict(at=float(q),flow_l_s=round(float(Q[k]),3),through_and_back=round(float(W_.sum()*h*h*1e-3),3),cm2=round(float(m.sum()*h*h/100),2),p=round(float(p),2),total_p=round(float(t),2),T=round(float((v[:,4]*w).sum()/w.sum()),3),box=[[float(round(x[:,b].min()*h+lo[a[b]])),float(round(x[:,b].max()*h+lo[a[b]]))] for b in(0,1)]))
    return R
def guards(f):
    """down behind each guard: l/s (mass, at room density) and the warmth the air brings, for each carried heat (its source 1, room 0), at the top z 400 and at the bottom z 262; and up round each motor's can"""
    o=np.load(f); sh=tuple(o["shape"]); h=float(o["h"]); lo=o["lo"]; ij=np.array(np.unravel_index(o["idx"],sh)).T; p=lo+(ij+.5)*h; C=float(o["C"]) if "C" in o.files else 60.; w=o["u"][:,2]*(1+o["u"][:,3]/(RHO*C*C/3))*h*h*1e-3; R={}
    for n,s in(("left",1),("right",-1)):
        for q,y0 in((400,49.5),(262,33.)):
            m=(ij[:,2]==int((q-lo[2])/h))&(p[:,1]*s>y0)&(p[:,1]*s<57)&(p[:,0]>-52)&(p[:,0]<10); g=-w[m]; t=max(g.sum(),1e-6); d=np.clip(g,0,None); R[f"{n}_z{q}"]=dict(l_s=round(float(g.sum()),3),warmth=[round(float((d*T[m]).sum()/max(d.sum(),1e-9)),3) for T in o["T"]])
    m=(ij[:,2]==int((205-lo[2])/h))&(np.abs(p[:,1])<34)&(p[:,0]<18)&(p[:,0]>-54); R["past_the_ankle_can_z205"]=dict(down=round(float(-np.clip(w[m],None,0).sum()),3),up=round(float(np.clip(w[m],0,None).sum()),3)); print("guards",json.dumps(R),flush=True); return R
REGION=dict(inlet=((20,42),(-26,26),(150,172)),ribs=((21,42),(-30,30),(176,246)),under_the_battery=((6,40),(-30,30),(276,300)),duct_beside_the_battery=((-16,14),(-46,46),(300,328)),duct_behind_the_battery=((-52,0),(-46,46),(330,372)),guard_left=((-48,10),(46,60),(260,420)),guard_right=((-48,10),(-60,-46),(260,420)),ankle_motor_hollow=((-54,8),(-32,32),(170,240)),behind_the_knee=((-60,-16),(-19,19),(262,410)))
def regions(f):
    """is a region driven by the fans or by warm air? Gr/Re2 = g dT D/(313 K v2), D four times the air over its walls, v the mean speed, for each 10 K between wall and air (to be scaled with the case's own difference). Under 0.1 the fans rule, over 1 warm air does. Boxes, coarse; the solve itself knows no buoyancy"""
    o=np.load(f); sh=tuple(o["shape"]); h=float(o["h"]); lo=o["lo"]; A=np.zeros(int(np.prod(sh)),bool); A[o["idx"]]=1; A=A.reshape(sh); V=np.zeros(int(np.prod(sh)),np.float32); V[o["idx"]]=np.sqrt((o["u"][:,:3]**2).sum(1)); V=V.reshape(sh); R={}
    for n,b in REGION.items():
        c=tuple(slice(max(0,int((p-lo[a])/h)),int((q-lo[a])/h)) for a,(p,q) in enumerate(b)); m=A[c]; k=int(m.sum()); wet=sum(int((np.diff(m.astype(np.int8),axis=a)!=0).sum()) for a in range(3))
        if not k or not wet: continue
        D=4*k*h/wet*1e-3; v=float(V[c][m].mean()); R[n]=dict(speed=round(v,3),Dh_mm=round(D*1e3,1),Re=round(v*D/NU),Gr_over_Re2_per_10K=float("%.2g"%(9.81*10/313*D/max(v,1e-3)**2)),share_of_air_over_1=round(float((9.81*10/313*D/np.maximum(V[c][m],1e-3)**2>1).mean()),2)); print(n,R[n],flush=True)
    return R
def read(f):
    for a,st in((2,10.),(0,10.)):
        print("across","xyz"[a]); [print(r["at"],*[r[k] for k in("flow_l_s","through_and_back","cm2","p","total_p","T","box")]) for r in levels(f,a,st)]
if __name__=="__main__": {"solid":lambda a:solid(a[0],a[1],float(a[2])),"leaks":lambda a:leaks(a[0]),"skin":lambda a:skin(a[0],a[1]),"close":lambda a:close(a[0],a[1]),"read":lambda a:read(a[0]),"regions":lambda a:regions(a[0]),"rooms":lambda a:rooms(a[0]),"run":lambda a:run(a[0],a[1],float(a[2]),*map(float,a[3:]))}[sys.argv[1]](sys.argv[2:])
