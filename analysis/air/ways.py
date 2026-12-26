"""Is the air's way open where it must be and shut where it must be? Counted on the leg's own solids, no flow solved.
   python analysis/air/ways.py                  the working copy (v2/out, v2/mesh)
   python analysis/air/ways.py --rev c4c4d9f    a commit
   python analysis/air/ways.py --quick           sections only, about a minute; the leaks take three more
   python analysis/air/ways.py --each            the leak also space by space (slower; one gap can stand in several lines, do not add them)
   python analysis/air/ways.py --test           planted faults must be seen: chimney shut, slot at the wall open, slot behind the chimneys open
Open places: the least section (smallest cut, 1 mm cells) from inlet to exit, part by part. Leaks: the least section between two spaces that should be apart (0.5 mm cells, 1 mm where the way is wide). Cell faces overstate slanting places up to 1.7 times, so every figure is an 'at most'; gaps from 0.5 mm on are surely seen, thinner ones by luck: a pass does not mean tight.
chimney_to_room is for comparing two shapes only: it also counts other ways round the knee and stays near 6.6 with the slot behind the chimney shut.
Ends with 1 when a section is under or the leaks are over the limits in LIMITS. Knee straight. Nothing here has been built."""
import sys,os,json,io,subprocess,tarfile,tempfile,time,numpy as np
os.environ.setdefault("OMP_NUM_THREADS","2")
from numba import njit; from scipy import ndimage as nd; from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import maximum_flow
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..")); H=.5; LO=np.array((-72.,-64.,140.)); HI=np.array((52.,64.,474.)); N=np.round((HI-LO)/H).astype(int); MOD="socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()
LIMITS=dict(inlet=2.5,ribs=4.,under_battery_left=1.4,under_battery_right=1.4,fan_to_chimney_left=1.9,fan_to_chimney_right=1.9,chimney_to_guard_left=1.4,chimney_to_guard_right=1.4,guard_to_exit_left=1.4,guard_to_exit_right=1.4,over_the_board=3.,leaks_before_the_fans=.2)       # cm2; the leak: coordinator, 24 Dec; the rest: a little under what the hand sum in analysis/leg2/onelayout.py leans on
@njit(cache=True)
def fill(V,F,lo,h,n,G,lab):
    """one closed piece by signed crossings along z"""
    a=np.zeros((n[0],n[1],n[2]+1),np.int16)
    for f in range(F.shape[0]):
        p,q,r=V[F[f,0]],V[F[f,1]],V[F[f,2]]; d=(q[0]-p[0])*(r[1]-p[1])-(r[0]-p[0])*(q[1]-p[1])
        if d==0.: continue
        i0=max(0,int(np.ceil((min(p[0],q[0],r[0])-lo[0])/h-.5))); i1=min(n[0]-1,int(np.floor((max(p[0],q[0],r[0])-lo[0])/h-.5))); j0=max(0,int(np.ceil((min(p[1],q[1],r[1])-lo[1])/h-.5))); j1=min(n[1]-1,int(np.floor((max(p[1],q[1],r[1])-lo[1])/h-.5)))
        for i in range(i0,i1+1):
            x=lo[0]+(i+.5)*h
            for j in range(j0,j1+1):
                y=lo[1]+(j+.5)*h; u=((q[0]-x)*(r[1]-y)-(r[0]-x)*(q[1]-y))/d; v=((r[0]-x)*(p[1]-y)-(p[0]-x)*(r[1]-y))/d; w=1.-u-v
                if u<0 or v<0 or w<0: continue
                k=int(np.ceil((u*p[2]+v*q[2]+w*r[2]-lo[2])/h-.5)); k=0 if k<0 else n[2] if k>n[2] else k; a[i,j,k]+= -1 if d>0 else 1
    for i in range(n[0]):
        for j in range(n[1]):
            s=0
            for k in range(n[2]+1): s+=a[i,j,k]
            if s!=0: continue
            for k in range(n[2]):
                s+=a[i,j,k]
                if s>0: G[i,j,k]=lab
def solids(rev=None):
    """1 solid, 2 filter foam (air may pass), 3 fan"""
    t=None; base=ROOT
    if rev: t=tempfile.TemporaryDirectory(); base=t.name; tarfile.open(fileobj=io.BytesIO(subprocess.run(["git","-C",ROOT,"archive",rev,"v2/out","v2/mesh"],check=True,stdout=subprocess.PIPE).stdout)).extractall(base,filter="data")
    G=np.zeros(tuple(N),np.uint8)
    for m in MOD:
        Z=np.load(f"{base}/v2/mesh/{m}.npz")
        for p in json.load(open(f"{base}/v2/out/{m}.json"))["parts"]:
            i=p["id"]
            if i+":v" not in Z.files or i=="fan_rotor": continue
            V0=Z[i+":v"]; V0=V0/1000. if V0.dtype.kind=="i" else V0.astype(float); f=Z[i+":f"].astype(np.int64)
            for q in np.array(p["T"],float).reshape(-1,3,4):
                V=V0@q[:,:3].T+q[:,3]+(1.3e-4,2.1e-4,0); a=np.maximum(np.floor((V.min(0)-LO)/H).astype(int)-1,0); b=np.minimum(np.ceil((V.max(0)-LO)/H).astype(int)+1,N)
                if (b>a).all(): fill(V,f,LO+a*H,H,b-a,G[a[0]:b[0],a[1]:b[1],a[2]:b[2]],2 if i=="inlet_filter" else 3 if i.startswith("fan_") and "collar" not in i else 1)
    if t: t.cleanup()
    return G
X,Y,Z=[LO[a]+(np.arange(N[a])+.5)*H for a in range(3)]; x,y,z=X[:,None,None],Y[None,:,None],Z[None,None,:]
def flow(g,src,dst,fat=None):
    """least number of cell faces that parts src from dst in the air g; fat: labels of wide pockets, each taken as one node (the cut then never runs through a pocket, so it can only come out larger)"""
    I=np.full(g.shape,-1,np.int32); src=src&g; dst=dst&g&~src
    if not src.any() or not dst.any(): return float("nan")
    m=g&~src&~dst
    if fat is None: n=int(m.sum()); I[m]=np.arange(n)
    else: P=m&(fat>0); u_,j_=np.unique(fat[P],return_inverse=True); q=m&~P; n0=len(u_); n=n0+int(q.sum()); I[P]=j_.ravel(); I[q]=np.arange(n0,n)
    I[src]=n; I[dst]=n+1; A,B=[],[]
    for a in range(3):
        p,w=I[tuple(slice(0,-1) if b==a else slice(None) for b in range(3))].ravel(),I[tuple(slice(1,None) if b==a else slice(None) for b in range(3))].ravel(); k=(p>=0)&(w>=0)&(p!=w); A+=[p[k],w[k]]; B+=[w[k],p[k]]
    A,B=np.concatenate(A),np.concatenate(B); T_=time.time(); M=coo_matrix((np.ones(len(A),np.int32),(A,B)),shape=(n+2,n+2)).tocsr(); v=int(maximum_flow(M,n,n+1,method="dinic").flow_value); os.environ.get("TALK") and print("   cells",n,"cut",v,"s",round(time.time()-T_,1),flush=True); return v
def half(m,most=4): k=[s//2 for s in m.shape]; return m[:2*k[0],:2*k[1],:2*k[2]].reshape(k[0],2,k[1],2,k[2],2).sum((1,3,5))>=most
def box(a,b,c,d,e,f): return (x>a)&(x<b)&(y>c)&(y<d)&(z>e)&(z<f)
def crop(m): return tuple(slice(max((int(v.min())-2)//2*2,0),int(v.max())+3) for v in np.nonzero(m)) if m.any() else (slice(0,2),)*3
def edge(a,m):
    """free surface of a box m inside the air a, in cell faces: no cut from it can be larger"""
    m=m&a; return sum(int(((m[t]!=m[u])&a[t]&a[u]).sum()) for t,u in(((slice(1,None),),(slice(0,-1),)),((slice(None),slice(1,None)),(slice(None),slice(0,-1))),((slice(None),slice(None),slice(1,None)),(slice(None),slice(None),slice(0,-1)))))
def section(air,dom,src,dst,d):
    g=air&dom; c=crop(g); hg=half(g[c]); v=flow(hg,half((g&src)[c],1),half((g&dst)[c],1),nd.label(half((g&(d>6.))[c],8)&hg)[0]); 
    a=min(edge(hg,half((g&m)[c],1)) for m in(src,dst)) if v==v else 0
    if v==v and v>.75*a: print(f"   note: {v/100:.2f} cm2 may be only the size of the box it starts from or ends in ({a/100:.2f}); the way is at least that wide")
    return round(v/100,2) if v==v else 0.
def count(G,each=False,only=None):
    air=(G==0)|(G==2); t0=time.time(); o={}; hs=(np.abs(x+27)<20.6)&(np.abs(z-394.5)<20.6); ring=(np.hypot(x+27,z-394.5)<19)&(np.hypot(x+27,z-394.5)>10.2)
    d=nd.distance_transform_edt(air).astype(np.float32)*H; L,_=nd.label(d>4.); room=L==L[0,0,-1]; room=nd.binary_dilation(room,iterations=8,mask=air) if room.any() else room; del L
    inside=air&~room; do=lambda n:only is None or n in only
    if do("front"): o["inlet"]=section(air,(x>19)&(z<212),box(24,37,-22,22,152,158),box(27,40,-20,20,206,211),d); o["ribs"]=section(inside,(x>21)&(z>206)&(z<282),box(27,40,-24,24,206,211),box(6,38,-28,28,277,281),d)
    for n,s in(("left",1),("right",-1)):
        w=y*s
        if do("front"): o["under_battery_"+n]=section(inside,(z>276)&(z<424)&(w>-3)&(w<47)&(x>-52)&~(hs&(w>23.6)),box(6,38,-28,28,276,279),ring&(w>21.6)&(w<23.6),d)
        if do("chimney"): o["fan_to_chimney_"+n]=section(air,(x>-50)&(x<-5)&(w>37.4)&(w<49)&(z>372)&(z<446),ring&(w>37.5)&(w<39.5),(x>-47)&(x<-13)&(w>34)&(w<49)&(z>434)&(z<446),d)
        if do("front"): o["chimney_to_guard_"+n]=section(air,(x>-70)&(x<6)&(w>30)&(z>330)&(z<470)&~((x>-48)&(x<-6)&(w<49.5)&(z<424)),(x>-47)&(x<-13)&(w>34)&(w<49)&(z>422)&(z<436),(x>-62)&(x<14)&(w>47)&(w<60)&(z>326)&(z<340)&inside,d)
        if do("front"): o["guard_to_exit_"+n]=section(air,(w>26)&(z<336)&(z>150),(x>-62)&(x<14)&(w>47)&(w<60)&(z>322)&(z<335)&inside,room|((w<30)&(x<-20)&(z<245)),d)
    if do("front"): o["over_the_board"]=section(inside,(x>-14)&(x<20)&(z>258)&(z<300)&(np.abs(y)<46),box(11,20,-29,29,262,277),(x>-13)&(x<-1)&(np.abs(y)<44)&(z>262)&(z<300),d)
    for n,s in(("left",1),("right",-1)):       # with the guard's duct shut at z 330: how wide is the chimney open to the room behind the knee?
        w=y*s
        if do("top"): o["chimney_to_room_"+n]=section(air,(z>331)&(w>16)&(w<62)&(x<16)&~(hs&(w>23)&(w<37.4)),(x>-47)&(x<-13)&(w>37)&(w<46)&(z>418)&(z<450),room,d)
    if not do("leaks"): return o
    del inside; shut=(G==0)&~((x>21.5)&(z>236)&(z<240)&(np.abs(y)<34)); shut&=~(hs&(np.abs(y)>23.4)&(np.abs(y)<37.4)); Q=dict(suction=[(8,36,-20,20,276,280)],warm=[(-55,-40,-10,10,240,246)],intake=[(27,38,-20,20,196,212)],behind_the_fans=[(-36,-20,38,46,430,440),(-36,-20,-46,-38,430,440),(-30,-24,38,42,385,400),(-30,-24,-42,-38,385,400)]); J={}; todo=[("rest","suction"),("warm","intake")]+([("room","suction"),("warm","suction"),("behind_the_fans","suction")] if each else [])
    for w in(.8,1.6,2.5,3.5,5.,6.5,8.):       # spaces joined by a wide way are told apart only by a larger ball; the cut then runs through what is narrower than that ball
        fat=(d>w)&shut; L,_=nd.label(fat); e,ix=nd.distance_transform_edt(~fat,return_indices=True); m=shut&~fat&(e*H<=w+.01); L[m]=L[tuple(i[m] for i in ix)]; fat=L>0; del e,ix,m; S=dict(room={int(L[0,0,-1])})
        for n,B in Q.items():
            S[n]=set()
            for b in B:
                k=np.bincount(L[box(*b)&fat],minlength=1); k[0]=0
                S[n]|={int(k.argmax())} if k.any() else set()
        S["rest"]=S["room"]|S["warm"]|S["behind_the_fans"]
        for a,b in[t for t in todo if not S[t[0]]&S[t[1]]]:
            todo.remove((a,b)); one=lambda n:np.isin(L,list(S[n])) if S[n] else box(*Q[n][0]); u,v=one(a),one(b); hL=L[:L.shape[0]//2*2:2,:L.shape[1]//2*2:2,:L.shape[2]//2*2:2]; f=flow(half(shut),half(u,1)&~half(v,1),half(v,1),hL)*4 if w>.8 else flow(shut,u,v,L); J[a+" - "+b]=round(f*H*H/100,2) if f==f else 0.
        if not todo: break
    J.update({a+" - "+b:99. for a,b in todo})
    o["leaks_before_the_fans"]=J["rest - suction"]; o["leaks"]=J; o["s"]=round(time.time()-t0); return o
def judge(o): return [f"{k} {o[k]} cm2, limit {'most' if k.startswith('leaks') else 'least'} {v}" for k,v in LIMITS.items() if k in o and (o[k]>v if k.startswith("leaks") else o[k]<v)]
def main():
    a=sys.argv[1:]; rev=a[a.index("--rev")+1] if "--rev" in a else None; G=solids(rev); o=count(G,"--each" in a,("front","chimney","top") if "--quick" in a else None); print("commit",rev or "none: working copy"); print(json.dumps(o,indent=1))
    if "--test" in a:
        w=np.abs(y); C=G.copy(); C[((x>-49)&(x<-11)&(w>34)&(w<50)&(z>422)&(z<424))&(C==0)]=1; c=count(C,only=("chimney",)); del C; K=G.copy(); K[(((x>-60)&(x<-43)&(w>29)&(w<44)&(z>416)&(z<462))|((x>-60)&(x<-4)&(w>28)&(w<57)&(z>458)&(z<462)))&(K==0)]=1; k=count(K,only=("top",)); del K; F=G.copy(); m=(x>10)&(x<24.6)&(w<42)&(z>248.6)&(z<251.6)&(F==0); F[m]=1; f=count(F,only=("leaks",)); F[m&(x>16.5)&(x<20.5)&(w<28)]=0; p=count(F,only=("leaks",)); ok=[max(c["fan_to_chimney_left"],c["fan_to_chimney_right"])<.3,p["leaks"]["rest - suction"]-f["leaks"]["rest - suction"]>1.,min(o["chimney_to_room_"+n]-k["chimney_to_room_"+n] for n in("left","right"))>1.]
        print("planted: chimney shut",c["fan_to_chimney_left"],c["fan_to_chimney_right"],"seen" if ok[0] else "NOT SEEN","| slot shut, then open again",f["leaks"]["rest - suction"],p["leaks"]["rest - suction"],"seen" if ok[1] else "NOT SEEN","| slot behind the chimneys, as drawn and shut",[(o["chimney_to_room_"+n],k["chimney_to_room_"+n]) for n in("left","right")],"seen" if ok[2] else "NOT SEEN")
        if not all(ok): sys.exit(1)
    bad=judge(o); print("ways of the air: "+("; ".join(bad) if bad else ("all sections and leaks within their limits (gaps under 0.5 mm not counted)" if "leaks_before_the_fans" in o else "all sections within their limits; LEAKS NOT COUNTED in quick mode"))); sys.exit(1 if bad else 0)
if __name__=="__main__": main()
