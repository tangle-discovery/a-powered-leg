"""Can this leg be put together, and taken apart, by the steps written in order/*.json?   The prover's program: nobody else edits it.
  python order/prove.py kdrive            one module: its record, its benches, forwards and backwards.  Several names, or none for the whole leg with order/main.json
  python order/prove.py kdrive -v         every refusal in full (without -v: the first few of each sort)
  python order/prove.py kdrive --moving   the same bends, only pairs with that module
  python order/prove.py --moving          the finished leg bends as far as v2/layout.py says (KNEE flex_max, ANKLE pf and df), moving groups against the rest
  python order/prove.py --loose           what could still slide or fall out of the finished leg: each piece pushed six ways by 1 mm. A list, it does not change the verdict
  python order/prove.py all --write       also writes order/PROOF.md    (--fresh forgets the cache, -j processes, --out/--mesh/--order other folders)
Exit code 0 only if nothing is refused and nothing is left unjudged by the program itself.
HOW A STRAIGHT WAY IS JUDGED. Look along the way. On every ray, piece i can come in past piece j unless j has material farther out than i's innermost material. That decides the whole way, from infinity to rest, at once: there are no
steps along it to jump over a thin wall. Rays stand h apart; a pair is blocked when a square of k x k struck rays exists, k = 4, h = w/3. w is the mesh's own error for that pair: the larger chord error of the two pieces
(kit.py's rule: a 900th of the piece's length, 0.02 to 0.12 mm) + 0.01. A curved shaft in a curved bore of the same size never makes a struck square as wide as w, so nothing sound is refused for its mesh; any
obstacle that hides a square of 1.34 w (0.04 mm on small parts, 0.17 on the largest), square to the rays, and stands more than w deep in the way, is always found. Narrower bites are measured and the widest is printed.
Backwards: the leg is taken apart from the finished state in reverse, on a second, turned set of rays (31 degrees, other offsets). Both must agree.
WHAT A DECLARED FIT ALLOWS. Only its overlap at rest, up to max_mm3, between those two kinds: a struck ray is excused only where, on that same ray, the bite on the way lies inside the overlap at rest; for thread, press and soft also
where that overlap is at least 0.3 mm long on the ray, so that a screw may come out at the far side of its thread. So a thread or a press fit slides in, a shoulder on the wrong side does not. Beside the overlap of a screw and its own thread a bite no wider than a thread is deep
(0.11 of its diameter, 0.6 mm at most) is taken for the thread, and printed with its size. A thread must come with way "turns", and thread and press must be a rim (thread: 0.12 of its diameter; press: 0.04 mm and the mesh's error), not a solid core: a screw drawn into metal without a hole is refused.
BESIDES THE CONTRACT a step may say: along_own (the way in the piece's own coordinates, for many screws at once), along as a list (one way for each body), tails {"pieces":[..],"because":""} (soft pieces tied back: counted apart),
held {"until":"step","by":"a hand"} (a loose piece the hand holds till a later step), tool.bore (a hollow tool), tool.arm (short arm of a key), turned {pivot,axis,deg} (a bench that comes in turned), offset [x,y,z] (a piece comes to rest beside its place),
{"move":"bench:x" or "module/kind[0]" or a list of them,"pivot":..,"axis":..,"deg":..} or {"move":..,"by":[x,y,z]}, "lead":4 beside deg for a nut going on to its screw, "way":"turns" and "tool" beside by for screws that wait proud in their thread and are turned home (turns or slides what is there; a list of deg or by moves the pieces one after the other), {"remove":"tool:x","along":[the way out]}.
order/main.json calls a module's own step on the leg with {"do":"step id"} or {"do":"first..last"}. "tools" in an order file: {"drive cradle":{"solids":[{"box":[x,y,z],"at":[centre],"turn":[rx,ry,rz]},{"cylinder":[r,h],"at":..,"turn":..}],"minus":[..]}}; it goes in with "add":["tool:drive cradle"]."""
import sys,os,json,time,argparse,hashlib,pickle,re,collections
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE); sys.path[:]=[q for q in sys.path if os.path.abspath(q or ".")!=ROOT+"/v2"]      # v2/socket.py must not stand in for Python's own
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMBA_NUM_THREADS"): os.environ[k]="1"
WORK=os.path.expanduser("~/v2/log"); os.makedirs(WORK+"/numba",exist_ok=True); os.environ.setdefault("NUMBA_CACHE_DIR",WORK+"/numba")
import numpy as np, multiprocessing as mp, manifold3d as m3
from numba import njit
VERSION="10"; MIN=.5; TOUCH=.3; K=4                                      # mm3 of overlap that must be declared (contract); mm of gap still called touching (v2/pairs.py); struck rays a side
JUDGED=("straight","turns"); BYREASON=("bent","poured","soldered","wound","laid"); GROWS={"laid":"carbon|glass|paint|grease|pcb_gold|solder","wound":"copper_wire|carbon|glass|braid","bent":"copper_wire","poured":"plastic|rubber|silicone|foam|glass|solder|carbon|grease|ptfe|nylon|brake|paint|led|magnet","soldered":"solder|copper|chip|ceramic|pcb|plastic|nickel|brass|led|heatshrink|magnet"}      # what is made or fixed in its place by that process; everything else that is not on the list of soft kinds is stiff there
MADE=re.compile("solder|pcb_gold|paint|grease")                          # comes into being where it is: there is no way in to look for
CLASSES=("proven","way found by the program","made there, tool reaches","not judged","stiff, excused","first on its bench","neighbours not tested","refused")
KINDS=("press","thread","weld","solder","glue","moulded","soft"); FROM=("published","measured","computed","assumed")
FASTENER=re.compile("screw|bolt|nut|stud|insert|mount|clamp")
FINGER,TWEEZER,PALM,ARM=14.,3.,40.,.35                                    # mm: fingertip, tweezer prong, half a fist; short arm of a hex key / its long arm. Assumed
MODS="socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()
# ------------------------------------------------------------------ rays
@njit(cache=True)
def raster(Q,F,x0,y0,h,nu,nv,s):
    """on every ray (x0+u h, y0+v h): the largest s*z of the mesh, -inf where there is none"""
    out=np.full((nv,nu),-np.inf,np.float32); x1=x0+(nu-1)*h; y1=y0+(nv-1)*h
    for t in range(F.shape[0]):
        a,b,c=F[t,0],F[t,1],F[t,2]; ax,ay,bx,by,cx,cy=Q[a,0],Q[a,1],Q[b,0],Q[b,1],Q[c,0],Q[c,1]
        lx=min(ax,bx,cx); hx=max(ax,bx,cx); ly=min(ay,by,cy); hy=max(ay,by,cy)
        if hx<x0 or lx>x1 or hy<y0 or ly>y1: continue
        A=(bx-ax)*(cy-ay)-(by-ay)*(cx-ax)
        if abs(A)<1e-12: continue
        az,bz,cz=s*Q[a,2],s*Q[b,2],s*Q[c,2]; gx=((bz-az)*(cy-ay)-(cz-az)*(by-ay))/A; gy=((cz-az)*(bx-ax)-(bz-az)*(cx-ax))/A; lo=min(az,bz,cz); hi=max(az,bz,cz)
        v0=max(0,int(np.ceil((ly-y0)/h))); v1=min(nv-1,int(np.floor((hy-y0)/h)))
        for v in range(v0,v1+1):
            y=y0+v*h; p=np.inf; q=-np.inf
            for e in range(3):
                if e==0: ux,uy,wx,wy=ax,ay,bx,by
                elif e==1: ux,uy,wx,wy=bx,by,cx,cy
                else: ux,uy,wx,wy=cx,cy,ax,ay
                if uy==wy:
                    if uy==y: p=min(p,ux,wx); q=max(q,ux,wx)
                elif min(uy,wy)<=y<=max(uy,wy): x=ux+(y-uy)/(wy-uy)*(wx-ux); p=min(p,x); q=max(q,x)
            if p>q: continue
            for u in range(max(0,int(np.ceil((p-x0)/h))),min(nu-1,int(np.floor((q-x0)/h)))+1):
                z=az+gx*(x0+u*h-ax)+gy*(y-ay); z=lo if z<lo else hi if z>hi else z
                if z>out[v,u]: out[v,u]=z
    return out
@njit(cache=True)
def struck(N,B,eps,ON,OB,ez,use,run,off):
    """N = -(innermost of i), B = outermost of j; ON, OB the same for their overlap at rest. off: rays left out altogether. use 1: a ray is excused where the bite lies inside that overlap; 2: also where the overlap is at least run long on it. Largest square of struck rays (not excused), its corner, and how deep the bite is there"""
    nv,nu=N.shape; row=np.zeros(nu+1,np.int32); best=0; bv=bu=0; deep=0.
    for v in range(nv):
        prev=0
        for u in range(nu):
            old=row[u+1]; d=B[v,u]+N[v,u]; hit=d>eps
            if hit and use and ON[v,u]>=N[v,u]-ez and OB[v,u]>=B[v,u]-ez: hit=False
            if hit and use==2 and (OB[v,u]+ON[v,u]>=run or off[v,u]): hit=False
            if hit:
                m=min(prev,row[u],old)+1; row[u+1]=m
                if m>best: best=m; bv=v; bu=u; deep=d
            else: row[u+1]=0
            prev=old
    return best,bv,bu,deep
NONE=np.zeros((1,1),np.bool_)
def beside(M,n):
    """the rays within n of a ray that has material"""
    from scipy.ndimage import maximum_filter; return maximum_filter(np.isfinite(M),2*n+1)
@njit(cache=True)
def square(M):
    nv,nu=M.shape; row=np.zeros(nu+1,np.int32); best=0
    for v in range(nv):
        prev=0
        for u in range(nu):
            old=row[u+1]
            if np.isfinite(M[v,u]): row[u+1]=min(prev,row[u],old)+1; best=max(best,row[u+1])
            else: row[u+1]=0
            prev=old
    return best
def unit(d): d=np.asarray(d,float); return d/np.linalg.norm(d)
def basis(z,twist=0.):
    """rows: two directions across, then z"""
    z=unit(z); a=np.eye(3)[int(np.argmin(abs(z)))]; u=unit(a-z*(a@z)); v=np.cross(z,u); c,s=np.cos(twist),np.sin(twist); return np.stack([c*u+s*v,c*v-s*u,z])
def rot(u,a): a=np.radians(a); X=np.array([[0,-u[2],u[1]],[u[2],0,-u[0]],[-u[1],u[0],0]]); return np.eye(3)+np.sin(a)*X+(1-np.cos(a))*X@X
def about(p,u,a): R=rot(unit(u),a); p=np.asarray(p,float); return np.c_[R,p-R@p]
def mul(A,B): return np.c_[A[:,:3]@B[:,:3],A[:,:3]@B[:,3]+A[:,3]]
def inv(A): return np.c_[A[:,:3].T,-A[:,:3].T@A[:,3]]
# ------------------------------------------------------------------ the leg
def chord(V): return min(.12,max(.02,np.linalg.norm(np.ptp(V,0))/900))
def softlist(path,mat):
    """which kinds are soft is declared, never guessed: order/soft.json {"reasons":{name:{"why":"..","materials":[..]}},"soft":{section:{name:[kinds]}}}. A kind that is not on it, or whose reason is empty, or that is made of something the reason does not speak of, is stiff
    -> (the soft kinds, those of them that are made to be squeezed ("squeezed":true at the reason), lines to say)"""
    try: J=json.load(open(path)); W=J["reasons"]; A=[((M,i),n) for M,q in J["soft"].items() for n,I in q.items() for i in I]
    except FileNotFoundError: return set(),set(),["SOFT LIST: there is none, so every piece is judged as stiff"]
    ok=set(); seal=set(); bad=collections.defaultdict(list)
    for k,n in A:
        w=W.get(n) or {}
        if k not in mat: k[0] in {q[0] for q in mat} and bad["is on the list but not in the leg"].append(k)
        elif not str(w.get("why") or "").strip(): bad["has no reason, so it is judged as stiff"].append(k)
        elif mat[k] not in w.get("materials",[]): bad[f"is made of something its reason '{n}' does not speak of, so it is judged as stiff"].append(k)
        else: ok.add(k); w.get("squeezed") and seal.add(k)
    return ok,seal,[f"SOFT LIST: {len(ok)} kinds are soft, each with a reason; every other kind is judged as stiff"]+[f"SOFT LIST: {', '.join('/'.join(k) for k in sorted(v))} {t}" for t,v in sorted(bad.items())]
class Leg:
    """P: every piece of v2/out, placed (the first N). After them: tools that stand in the leg for a while, and pieces standing somewhere else for a while"""
    def __init__(s,out,mesh,order=None):
        s.P=[]; s.G={}; s.kinds={}; s.at={}; s.bad=[]; s.mat={}; s.group={}; s.H={}
        real=os.path.abspath(out)==ROOT+"/v2/out"; s.lost=[]                # the leg has its twelve sections by name and nothing else; another folder (the planted tests) has what lies in it
        for M in MODS if real else sorted(f[:-5] for f in os.listdir(out) if f.endswith(".json")):
            q=f"{mesh}/{M}.npz"
            for again in(1,0):                                           # a section may be half written at this moment
                try: J=json.load(open(f"{out}/{M}.json")); J["parts"]; assert J["module"]==M; break
                except Exception as e: J=None; why=f"v2/out/{M}.json is missing or cannot be read ({type(e).__name__})"; again and time.sleep(1)
            if J is None: s.lost.append((M,why)); continue
            if not os.path.exists(q): s.bad.append((M,"no meshes at all: python v2/meshes.py unpack")); Z={}
            else: Z=np.load(q)
            for p in J["parts"]:
                k=(M,p["id"]); s.kinds[k]=p; s.mat[k]=p["mat"]; s.group[k]=p.get("group","")
                if p["id"]+":v" not in Z:
                    if Z: s.bad.append((M,f"{p['id']}: in v2/out but has no mesh"))
                    continue
                V=Z[p["id"]+":v"]; V=V/1000. if V.dtype.kind=="i" else np.round(V.astype(float),3); F=Z[p["id"]+":f"].astype(np.int32); s.shape(k,V,F)
                a,b,c=(V[F[:,i]] for i in range(3)); vol=abs(np.einsum("ij,ij->",a,np.cross(b,c))/6); w=p.get("vol_mm3") or 0
                if w>1 and abs(vol-w)>.12*w: s.bad.append((M,f"{p['id']}: the mesh holds {vol:.1f} mm3, v2/out says {w:.1f}: list and mesh are not from the same run, or its solids overlap each other, or a face is turned"))
                s.at[k]=[s.put(k,n,t) for n,t in enumerate(np.array(p["T"],float).reshape(-1,3,4))]
        s.N=len(s.P); s.ready(); s.soft,s.seals,s.softsay=softlist((order or ROOT+"/order")+"/soft.json",s.mat)
    def shape(s,k,V,F):
        s.G[k]=(V,F); s.H[k]=(hashlib.md5(np.round(V,3).tobytes()+F.tobytes()).digest(),chord(V),np.array([[x,y,z] for x in(V[:,0].min(),V[:,0].max()) for y in(V[:,1].min(),V[:,1].max()) for z in(V[:,2].min(),V[:,2].max())]))
    def put(s,k,n,t,note=""):
        h,e,box=s.H[k]; s.P.append(dict(k=k,n=n,T=t,e=e,note=note,box=box@t[:,:3].T+t[:,3],sig=hashlib.md5(h+(np.round(t,4)+0.).tobytes()).digest())); return len(s.P)-1
    def ready(s):
        W=[s.world(i) for i in range(len(s.P))]; s.box=np.array([p["box"] for p in s.P]); s.lo=np.array([w.min(0) for w in W]); s.hi=np.array([w.max(0) for w in W]); s.e=np.array([p["e"] for p in s.P])
    def world(s,i): p=s.P[i]; return s.G[p["k"]][0]@p["T"][:,:3].T+p["T"][:,3]
    def name(s,i): p=s.P[i]; return "/".join(p["k"])+(f"[{p['n']}]" if len(s.at.get(p["k"],()))>1 else "")+p["note"]
    def kind(s,i): return "/".join(s.P[i]["k"])
def weld(V,F):
    for d in(4,3,2):
        U,inv=np.unique(np.round(V,d),axis=0,return_inverse=True); f=inv.reshape(-1)[F]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
        try: m=m3.Mesh(U.astype("f4"),f.astype("u4")); m.merge(); q=m3.Manifold(m)
        except Exception: continue
        if q.status()==m3.Error.NoError and q.volume()>0: return q
_C=collections.OrderedDict(); _Q=collections.OrderedDict(); _D=collections.OrderedDict(); _T=collections.OrderedDict(); DOTS=collections.OrderedDict()                # each process keeps the solids and projections it used last
def keep(C,k,f,n):
    if k not in C:
        while len(C)>=n: C.popitem(last=False)
        C[k]=f()
    C.move_to_end(k); return C[k]
def own_solid(k): return keep(_C,k,lambda:weld(*L.G[k]),250)
def solid(i): m=own_solid(L.P[i]["k"]); return None if m is None else m.transform(L.P[i]["T"])
# ------------------------------------------------------------------ two pieces
def at_rest(ij):
    """overlap in mm3; or 0 / -1: no overlap and touching / apart; None: a mesh is not closed, unjudged"""
    a,b=solid(ij[0]),solid(ij[1])
    if a is None or b is None: return None
    v=(a^b).volume(); return v if v>1e-4 else 0. if a.min_gap(b,TOUCH+.05)<=TOUCH else -1.
@njit(cache=True)
def _deepest(P,A,B,C):
    """the largest of the distances from the points P to the nearest triangle"""
    top=0.
    for x in range(len(P)):
        p=P[x]; best=1e18
        for y in range(len(A)):
            lb=0.
            for c in range(3):
                lo=min(A[y,c],B[y,c],C[y,c]); hi=max(A[y,c],B[y,c],C[y,c]); g=max(0.,lo-p[c],p[c]-hi); lb+=g*g
            if lb>=best: continue
            a=A[y]; u=B[y]-a; v=C[y]-a; w=p-a; uu=(u*u).sum(); vv=(v*v).sum(); uv=(u*v).sum(); wu=(w*u).sum(); wv=(w*v).sum(); D=uu*vv-uv*uv
            if D>1e-14:
                q=(vv*wu-uv*wv)/D; t=(uu*wv-uv*wu)/D
                if q>=0 and t>=0 and q+t<=1: best=min(best,((w-q*u-t*v)**2).sum())
            for g_,h in((a,u),(a,v),(B[y],C[y]-B[y])):
                l=(h*h).sum(); q=min(1.,max(0.,((p-g_)*h).sum()/l)) if l>0 else 0.; best=min(best,((p-g_-q*h)**2).sum())
            if best<=top: break                                          # no deeper than one already found
        if best>top: top=best
    return top**.5
def job_deep(ij):
    """how deep two pieces that overlap stand in one another, mm: the point of the shared body that lies farthest from either skin. A ring drawn 0.2 mm too large for its bore gives 0.2"""
    a,b=solid(ij[0]),solid(ij[1])
    if a is None or b is None: return None
    m=a^b
    if m.volume()<=1e-4: return 0.
    size=np.ptp(np.array(m.bounding_box()).reshape(2,3),0).max(); h=max(.25,size/60); m=m.refine_to_length(h); P=np.unique(np.round(np.asarray(m.to_mesh().vert_properties)[:,:3],3),axis=0).astype(float); P=P[::max(1,len(P)//4000)]; out=[]
    for q in(a,b): M=q.to_mesh(); X=np.asarray(M.vert_properties)[:,:3].astype(float); F=np.asarray(M.tri_verts); out.append(float(_deepest(P,X[F[:,0]],X[F[:,1]],X[F[:,2]])))
    return max(out)
def job_press(a):
    """spring i, pieces B that move by q (None: they stand where they are): how far do they press it, mm: of all lines along e, the own axis of a coil (None: along their way at the spring), the one on which the part of the spring they sweep over is longest, from its first point to its last. A thin arm that has gone right through counts with its whole way"""
    i,B,q,ax=a; m=solid(i); S=[solid(z) for z in B]
    if m is None or any(z is None for z in S): return None
    at=lambda x:(lambda M:M[:,:3]@((L.lo[i]+L.hi[i])/2)+M[:,3])(along_path(q,x)); e=at(1.)-at(0.) if q else np.zeros(3)
    if q and ax is not None: e=np.array(ax)*np.linalg.norm(e)              # as many looks as the way is long
    if np.linalg.norm(e)<1e-6: return max([job_deep((i,z)) or 0. for z in B] or [0.])
    e=unit(e); W=[]; n=max(16,min(200,int(np.linalg.norm(at(1.)-at(0.))/.1)))
    for x in np.linspace(0,1,n+1):
        M=along_path(q,x)
        for z in S:
            v=z.transform(M)^m
            if v.volume()>1e-4: W.append(v)
    if not W: return 0.
    W=m3.Manifold.batch_boolean(W,m3.OpType.Add); P=np.asarray(W.to_mesh().vert_properties)[:,:3]@e
    for t in np.arange(np.ptp(P),0,-.02):                                # do two points of it lie t apart on one such line?
        if (W^W.translate((e*t).tolist())).volume()>1e-5: return float(min(np.ptp(P),t+.02))         # the scan goes down by 0.02: said on the safe side
    return 0.
def job_solder(a):
    """does piece i lie on one of the metal pieces J, over 0.005 mm2 at least, within mm? A piece beside its pad does not"""
    i,J,mm=a; m=solid(i)
    if m is None: return None
    for q in J:
        n=solid(q)
        if n is None: continue
        z=(m^n).volume()
        if z>1e-3: return True
        for x in range(6):
            d=unit(L.P[i]["T"][:,x//2])*(1-2*(x%2))*(mm+.01)
            if (m.translate(d.tolist())^n).volume()-z>.005*.01: return True
    return False
def job_gap(ij):
    a,b=solid(ij[0]),solid(ij[1]); return None if a is None or b is None else 0. if (a^b).volume()>1e-4 else float(a.min_gap(b,.5))
def gives(k,J):
    """a stiff kind whose own row says that it springs, and by how much: "flex":{"mm":3,"how":"springs"}, up to 0.15 of its size; a coil spring up to free less solid length: "coil":{"free":7,"solid":3.4}, free being one of its drawn sizes -> mm, or None"""
    fx=((J.get(k[0]) or {}).get("kinds",{}).get(k[1]) or {}).get("flex"); num=lambda v:isinstance(v,(int,float)) and not isinstance(v,bool) and v>0
    if not isinstance(fx,dict) or fx.get("how")!="springs" or not num(fx.get("mm")): return None
    D=np.ptp(L.G[k][0],0); c=fx.get("coil"); ok=fx["mm"]<=.15*D.max()
    if isinstance(c,dict) and num(c.get("free")) and num(c.get("solid")): ok=fx["mm"]<=c["free"]-c["solid"]+1e-9 and np.abs(D-c["free"]).min()<=.3
    return float(fx["mm"]) if ok else None
HOW=("hook","latch","circlip","clip","keyhole","quarter turn","bayonet"); GRIP=re.compile("latch|hook|circlip|clip|keyhole|bayonet|snap|catch|detent|buckle"); BEHIND=.5; PLAY=1.
def turned_to_z(d):
    """3x4 that turns direction d into +z"""
    d=unit(d); e=unit(np.cross(d,[1,0,0] if abs(d[0])<.8 else [0,1,0])); return np.c_[np.stack([e,np.cross(d,e),d]),np.zeros(3)]
def job_hold(a):
    """the pieces I, pushed along d, against the pieces B in their drawn places. shift: B or I (which: "by" or "held") moved by that first, to see which way a spring helps
    -> (mm to the strike, or None if there is none within PLAY; area behind the keeper, mm2; how deep, mm: the widest circle that fits into the place where they meet, the least of all such places that are not mere slivers), or None: a mesh is not closed"""
    I,B,d,shift,which=a; A=[solid(i) for i in I]; C=[solid(i) for i in B]
    if any(q is None for q in A+C): return None
    A=m3.Manifold.batch_boolean(A,m3.OpType.Add); C=m3.Manifold.batch_boolean(C,m3.OpType.Add); d=unit(d)
    if shift: A,C=(A.translate(shift),C) if which=="held" else (A,C.translate(shift))
    rest=(A^C).volume(); grows=lambda t:(A.translate((d*t).tolist())^C).volume()-rest; t=next((t for t in np.arange(.05,PLAY+.026,.05) if grows(t)>RUB),None)
    if t is None: return ("free",0.,0.)
    new=(A.translate((d*(t+.3)).tolist())^C)
    if rest>1e-4: new=new-(A^C)
    P=[q for q in new.transform(turned_to_z(d)).project().decompose() if q.area()>.05]
    if not P: return (float(t),0.,0.)
    top=max(q.area() for q in P); W=[]
    for q in P:
        if q.area()<.1*top: continue
        lo,hi=0.,q.area()**.5
        for _ in range(12): z=(lo+hi)/2; lo,hi=(z,hi) if q.offset(-z,m3.JoinType.Round).area()>1e-6 else (lo,z)
        W.append(2*lo)
    return (float(t),float(sum(q.area() for q in P)),float(min(W)))
def seal_row(z):
    """what is wrong with the figures of a rubber kind's "squeezed" row, or None"""
    if isinstance(z,dict) and "not" in z: return None if set(z)=={"not"} and str(z["not"] or "").strip() else "'squeezed' with 'not' takes the reason why it is no squeezed ring, and no figures"
    if not isinstance(z,dict): return "'squeezed' must be {free, gap, mm, percent, by, between}"
    n=[z.get(q) for q in("free","gap","mm","percent")]; w=z.get("between")
    if not all(isinstance(q,(int,float)) and not isinstance(q,bool) and q>0 for q in n): return "'squeezed' needs free, gap, mm and percent, each more than 0"
    if not str(z.get("by") or "").strip(): return "'squeezed' needs by: whose figures these are"
    if not isinstance(w,list) or len(w)!=2 or any(tuple(str(q).split("/",1)) not in L.kinds for q in w): return "'squeezed' needs between: the two kinds it is squeezed between"
    if any(tuple(q.split("/",1)) in L.soft for q in w): return "'squeezed' names something soft as one of its two faces"
    if abs(n[0]-n[1]-n[2])>.02: return f"free size {n[0]:g} less gap {n[1]:g} is {n[0]-n[1]:.2f}, not the {n[2]:g} mm it states"
    if abs(100*n[2]/n[0]-n[3])>1: return f"{n[2]:g} mm of {n[0]:g} is {100*n[2]/n[0]:.0f} percent, not {n[3]:g}"
def band_of(dia):
    """how deep a thread of this diameter is: 0.11 d, 0.6 mm at most"""
    return min(.6,.11*dia)
def passes(i,j,d,twist,excuse):
    """can i come in along d with j already there? -> (struck width mm, needed width mm, depth, point, width of the solid core of the overlap, width of the bite that is not beside the overlap, diameter of the overlap)"""
    far=dia=0.
    R=basis(-unit(d),twist); w=max(L.e[i],L.e[j])+.01; h=w/(K-1); f=lambda q:keep(_Q,(q,R.tobytes()),lambda:L.world(q)@R.T,60); a,b=f(i),f(j); x0,y0=np.maximum(a[:,:2].min(0),b[:,:2].min(0)); x1,y1=np.minimum(a[:,:2].max(0),b[:,:2].max(0)); none=(0.,w,0.,None,0.,0.,0.)
    if x1-x0<w or y1-y0<w or b[:,2].max()<=a[:,2].min()+w: return none
    Fi,Fj=L.G[L.P[i]["k"]][1],L.G[L.P[j]["k"]][1]; x0+=h*(.3171 if not twist else .61); y0+=h*(.4537 if not twist else .23); nu,nv=int((x1-x0)/h)+1,int((y1-y0)/h)+1; best=none; O=None; core=0.; strip=max(K+2,int(5e6//nu)); v0=0
    while v0<nv:                                                          # long windows in strips that overlap by K rays
        n=min(strip,nv-v0); y=y0+v0*h; A=raster(a,Fi,x0,y,h,nu,n,-1.); B=raster(b,Fj,x0,y,h,nu,n,1.); q=struck(A,B,w,A,B,0.,0,0.,NONE)
        if q[0]>=K and excuse:
            if O is None: m=(solid(i)^solid(j)).to_mesh(); O=(np.asarray(m.vert_properties)[:,:3].astype(float)@R.T,np.asarray(m.tri_verts).astype(np.int32)); dia=float(np.sort(np.ptp(np.asarray(m.vert_properties)[:,:3]@basis(L.P[i]["T"][:,2]).T,axis=0))[1])
            ON,OB=raster(O[0],O[1],x0,y,h,nu,n,-1.),raster(O[0],O[1],x0,y,h,nu,n,1.); q=struck(A,B,w,ON,OB,max(.05,w),1,0.,NONE); rim=q[0]>=K or excuse==2
            if excuse>1:
                if rim: core=max(core,square(ON)*h)
                if q[0]>=K:
                    q=struck(A,B,w,ON,OB,max(.05,w),2,.3,np.zeros(ON.shape,np.bool_))
                    if q[0]>=K and excuse==2: far=max(far,struck(A,B,w,ON,OB,max(.05,w),2,.3,beside(ON,int(np.ceil(band_of(dia)/h))))[0]*h)
        if q[0]*h>best[0]: best=(q[0]*h,w,float(q[3]),np.round(np.array([x0+(q[2]-q[0]/2)*h,y+(q[1]-q[0]/2)*h,-A[q[1],q[2]]])@R,1).tolist())
        if v0+n>=nv: break
        v0+=n-K
    return (*best[:4],core,far,dia)
def blocks(s,w): return s>=(K-.5)*w/(K-1)
def job_way(a):
    """one piece i along d past all of J: what blocks it, the widest bite below the limit"""
    i,J,d,twist,exc=a; hit=[]; thin=0.; core=[]
    for n,(j,x) in enumerate(zip(J,exc)):
        s,w,deep,p,c,far,dia=passes(i,j,d,twist,x)
        if blocks(s,w): hit.append((n,round(s,3),round(deep,2),p,round(w,3),blocks(far,w),round(band_of(dia),3)))
        else: thin=max(thin,s)
        if x and c: core.append((n,round(c,3),round(dia,2)))
    return hit,round(thin,3),core
def job_open(a):
    i,J,d,tw,exc=a; R=basis(-unit(d)); b=L.box[i]@R.T; l,h=b.min(0),b.max(0)
    for j,x in zip(J,exc):
        c=L.box[j]@R.T
        if (c[:,:2].min(0)<h[:2]).all() and (c[:,:2].max(0)>l[:2]).all() and c[:,2].max()>l[2] and blocks(*passes(i,j,d,tw,x)[:2]): return True
    return False
def apart(C,j):
    """distance between the box of corners C and the box of piece j: never more than the true gap"""
    return np.linalg.norm(np.maximum(0,np.maximum(L.lo[j]-C.max(0),C.min(0)-L.hi[j])))
def along_path(q,x):
    """q: ("turn", pivot, axis, deg, lead) or ("slide", [x,y,z]); where it stands after the share x of it. lead: mm along the axis for each whole turn, as a nut goes on to its screw"""
    if q[0]=="slide": return np.c_[np.eye(3),np.array(q[1],float)*x]
    M=about(q[1],q[2],q[3]*x); M[:,3]+=unit(q[2])*q[4]*q[3]*x/360; return M
def trimmed(m,C,Ms):
    """solid m cut to the box in which the corners C stand under all the places Ms: what lies outside can never meet them"""
    if m.num_tri()<2500: return m
    W=np.concatenate([C@M[:,:3].T+M[:,3] for M in Ms]); lo,hi=W.min(0)-1,W.max(0)+1; return m^m3.Manifold.cube((hi-lo).tolist()).translate(lo.tolist())
def corners(i): a,b=L.lo[i],L.hi[i]; return np.array([[x,y,z] for x in(a[0],b[0]) for y in(a[1],b[1]) for z in(a[2],b[2])])
def job_path(a):
    """piece i turns, slides or screws a set amount past j. Steps as long as the gap allows; 0.25 mm of travel while they touch (0.05 for travel under 5 mm; 4 degrees for a nut on its screw). In and out run through the same places. -> worst growth of overlap over that at rest, after which share"""
    i,j,q=a; m,n=solid(i),solid(j)
    if m is None or n is None: return None
    S=np.hypot(np.radians(abs(q[3]))*np.linalg.norm(np.cross(L.box[i]-np.array(q[1]),unit(q[2])),axis=1).max(),q[4]*q[3]/360) if q[0]=="turn" else np.linalg.norm(q[1]); x=0.; base=(m^n).volume(); worst=(0.,0.); st=max(.25,S*4/abs(q[3])) if q[0]=="turn" and q[4] else .25 if S>5 else .05; end=-1.; C=L.box[i]; Cj=corners(j)
    while True:
        M=along_path(q,x/S); g=apart(C@M[:,:3].T+M[:,3],j)
        if g<1.:
            if x>end: end=min(S,x+40*st); Ms=[along_path(q,y/S) for y in np.linspace(x,end,12)]; near=trimmed(n,C,Ms); part=trimmed(m,Cj,[inv(M_) for M_ in Ms])      # only the neighbourhood of the next 40 steps; the margin of 1 mm covers the arc between the 12 places
            c=part.transform(M); v=(c^near).volume(); worst=max(worst,(v-base,x/S)); g=0. if v>1e-4 or st>=.5 else min(1.,c.min_gap(near,1.))
        if x>=S: return round(worst[0],3),round(worst[1],4)
        x=min(S,x+max(g,st))
# ------------------------------------------------------------------ tool and hand
def rod(p,d,r,l): return m3.Manifold.cylinder(l,r,r,24).transform(np.c_[basis(d).T,np.asarray(p,float)])
def ball(p): return m3.Manifold.sphere(PALM,24).translate(np.asarray(p,float).tolist())
def sector(p,ax,start,sweep,r,t):
    """a flat slice: what an arm of length r and thickness t sweeps"""
    a=np.radians(start+np.linspace(0,sweep,max(2,int(sweep/10))+1)); C=[(r*np.cos(x),r*np.sin(x)) for x in a]; C=C[:-1] if sweep>=360 else [(0,0)]+C
    return m3.CrossSection([np.array(C)]).extrude(t).transform(np.c_[basis(ax).T,np.asarray(p,float)])
def free(c,near):
    """the piece that is in the way of solid c, or None"""
    b=c.bounding_box(); lo,hi=np.array(b[:3]),np.array(b[3:])
    for j in near:
        if (L.lo[j]<hi).all() and (L.hi[j]>lo).all():
            m=solid(j)
            if m is None or (m^c).volume()>.3: return j                   # an open mesh is in the way until it is closed
def biting(body,partners,d):
    """how far a screw travels while its thread bites: the length, along its way, of what it shares with its partners"""
    z=-unit(d); out=0.
    for i in body:
        for q in partners:
            a,b=solid(i),solid(q)
            if a is None or b is None: continue
            c=a^b
            if c.volume()>1e-3: x=np.asarray(c.to_mesh().vert_properties)[:,:3]@z; out=max(out,float(x.max()-x.min()))
    return out
def fingers_turn(on,out,near):
    """can thumb and finger turn the screw 'on'? Two fingertips, each FINGER thick, on opposite sides of its head, 2 mm down its side (or as deep as the head is high), a fist behind them, free over 30 degrees in one go, as it takes to turn, let go and take again"""
    R=basis(out); X=np.concatenate([L.world(i) for i in on])@R.T; z=X[:,2].max(); top=X[X[:,2]>z-2]; c=(top[:,:2].min(0)+top[:,:2].max(0))/2; rad=np.linalg.norm(top[:,:2]-c,axis=1).max(); l=60.
    if free(ball(np.array([*c,z])@R+out*(l+PALM)),near) is not None: return False
    ok=[]
    for a in range(0,180,10):
        u=np.array([np.cos(np.radians(a)),np.sin(np.radians(a))]); ok.append(all(free(rod(np.array([*(c+u*e*(rad+FINGER/2+.05)),z-2])@R,out,FINGER/2,l+2),near) is None for e in(1,-1)))
    return any(all(ok[(a+k)%18] for k in range(4)) for a in range(18))
def tool_kind(t):
    n=t.get("name","").lower()
    return "spanner" if re.search("spanner|wrench",n) and not re.search("torque|socket",n) else "key" if re.search(r"\bkey\b|allen",n) and not re.search("driver|bit|torque",n) else "straight"
def job_reach(a):
    if len(a)>5:                                                         # the screw still stands a[5] mm out: the tool, or else the fingers, must reach it there
        body,near,d,tool,on,up=a; I=list(near)+[i for i in body if i not in on]; P=L.P; L.P=list(P); shift=-unit(d)*up; new={}
        try:
            for i in body: T_=P[i]["T"].copy(); T_[:,3]+=shift; new[i]=len(L.P); L.P.append(dict(P[i],T=T_))
            keep_=L.lo,L.hi; X=[L.world(new[i]) for i in body]; L.lo=np.concatenate([L.lo[:len(P)],[x.min(0) for x in X]]); L.hi=np.concatenate([L.hi[:len(P)],[x.max(0) for x in X]]); b=[new[i] for i in body]; q=reach_of((b,near,d,tool,[new[i] for i in on]))[0]
            if q is not None and fingers_turn([new[i] for i in on],-unit(d),[*near,*(new[i] for i in body if i not in on)]): q=None
            n=len(body); return None if q is None else (I.index(q[0]) if q[0] in I else -1,q[1]+", and no two fingertips reach its head"),None
        finally: L.P=P; L.lo,L.hi=keep_
    body,near,_,_,on=a; I=list(near)+[i for i in body if i not in on]; return tuple(None if q is None else (I.index(q[0]),q[1]) for q in reach_of(a))      # by position, so that the verdict outlives a new numbering
def reach_of(a):
    """tool and hand for one body in its place. -> (tool blocked by, what), (hand blocked by, what)"""
    body,near,d,tool,on=a; d=unit(d); out=-d; T=H=None
    if tool:
        to=-unit(tool.get("along") or d); R=basis(to); O=np.concatenate([L.world(i) for i in on]); X=O@R.T; D,l=float(tool["d"]),float(tool["l"]); z=X[:,2].max(); top=X[X[:,2]>z-.2] if tool.get("at","head")=="head" else X
        c=(top[:,:2].min(0)+top[:,:2].max(0))/2; tip=np.array([*c,z+.02])@R; kind=tool_kind(tool); others=list(near)+[i for i in body if i not in on]; most=lambda x:max(set(x),key=x.count)
        if kind=="spanner":
            Y=O@basis(out).T; mid=((Y.min(0)+Y.max(0))/2)@basis(out); th=.4*D; x=[free(sector(mid-out*th/2,out,s,30,l,th),others) for s in range(0,360,5)]
            if all(q is not None for q in x): T=(most(x),f"no 30 degrees free anywhere for the {l:g} mm handle")
        else:
            c=rod(tip,to,D/2,l); fine=tool.get("tip")                        # an iron, a needle: {"d":1,"l":10}, the thin end in front of the handle
            if fine: c=rod(tip,to,fine["d"]/2,fine["l"]+.01)+rod(tip+to*fine["l"],to,D/2,l-fine["l"])
            if tool.get("bore"): c-=rod(tip-to,to,tool["bore"]/2,l+2)
            x=free(c,others)
            if x is not None: T=(x,f"the {D:g} x {l:g} mm the tool needs is not free")
            elif kind=="key":
                e=tip+to*(l-D); arm=float(tool.get("arm",ARM*l))
                if free(sector(e,to,0,360,arm,D),others) is not None:
                    x=[free(sector(e,to,s,60,arm,D),others) for s in range(0,360,5)]
                    if all(q is not None for q in x): T=(most(x),f"the key cannot turn 60 degrees: its {arm:g} mm arm strikes at every angle")
            else:
                x=free(ball(tip+to*(l+PALM)),others)
                if x is not None: H=(x,f"no room for a fist ({2*PALM:g} mm) at the end of the tool")
        return T,H
    R=basis(out); X=np.concatenate([L.world(i) for i in body])@R.T; lo,hi=X.min(0),X.max(0); size=max(hi-lo); f=FINGER if size>=12 else TWEEZER; l=60.; c=(lo+hi)/2; who=[]
    for u in(0,-1,1):                                                    # one tip on the trailing face
        for v in(0,-1,1):
            q=c[:2]+np.array([u,v])*np.maximum((hi-lo)[:2]/2-f/2,0); p=np.array([*q,hi[2]+.05])@R; x=free(rod(p,out,f/2,l),near); x=free(ball(p+out*(l+PALM)),near) if x is None else x
            if x is None: return T,None
            who.append(x)
    for a in range(0,180,15):                                            # two tips on opposite sides, 5 mm down (or half its height)
        g=np.array([np.cos(np.radians(a)),np.sin(np.radians(a))]); s=X[:,:2]@g; dn=min(5.,(hi-lo)[2]/2); m=(s.max()+s.min())/2; mid=c[:2]+g*(m-c[:2]@g); x=None
        for e in(s.max()+f/2+.05,s.min()-f/2-.05):
            x=free(rod(np.array([*(mid+g*(e-m)),hi[2]-dn])@R,out,f/2,l+dn),near)
            if x is not None: break
        x=free(ball(np.array([*mid,hi[2]])@R+out*(l+PALM)),near) if x is None else x
        if x is None: return T,None
        who.append(x)
    return T,(max(set(who),key=who.count),f"no place for {'a fingertip (14 mm)' if f==FINGER else 'tweezers (3 mm prongs)'} with a fist behind it")
# ------------------------------------------------------------------ the order
class Order:
    def __init__(s,folder,only):
        s.J={}; s.no=[]; s.steps=collections.OrderedDict(); s.bench=collections.OrderedDict(); s.fits={}; s.squeeze={}; s.seal={}; s.holds=[]; s.main=None; s.pressed=[]; s.solder={}; s.stays=[]; s.nohold=set(); s.tools={}; s.noseal={}
        for M in MODS+sorted({k[0] for k in L.kinds}-set(MODS)):
            f=f"{folder}/{M}.json"
            if not os.path.exists(f):
                if M in only: s.refuse(M,"","record",f"order/{M}.json does not exist yet")
                continue
            try: s.J[M]=json.load(open(f)); s.J[M]["steps"],s.J[M]["kinds"]
            except Exception as e: s.J.pop(M,None); s.refuse(M,"","record",f"order/{M}.json cannot be read: {type(e).__name__} {e}")
        if os.path.exists(folder+"/main.json"): s.main=json.load(open(folder+"/main.json"))
        for M,J in s.J.items(): s.record(M,J)
        if s.main: s.jigs("main",s.main); [s.take("main",dict(t,bench=t.get("bench","leg"))) for t in s.main.get("steps",[]) if "do" not in t and "gap" not in t]; [s.refuse("main","","gap",str(t["gap"])) for t in s.main.get("steps",[]) if "gap" in t]
    def refuse(s,M,step,sort,text): s.no.append((M,step,sort,text))
    def record(s,M,J):
        ids={k[1] for k in L.kinds if k[0]==M}; Kd=J["kinds"]
        for i in sorted(ids-set(Kd)): s.refuse(M,"","record",f"kind {i} has no row")
        for i in sorted(set(Kd)-ids): s.refuse(M,"","record",f"row {i} is no kind of v2/out/{M}.json")
        for i,r in Kd.items():
            z=r.get("size") or {}; no=[q for q in("does","without") if not str(r.get(q) or "").strip()]; md=r.get("made")
            if not isinstance(md,list) or len(md)<3 or not all(str(q).strip() for q in md): no.append("made (a list: stock, shaping .. inspection)")
            if z.get("from") not in FROM: no.append("size.from")
            if z.get("from")=="published" and not z.get("link"): no.append("size.link (it says published)")
            if z.get("from")=="computed" and not z.get("note"): no.append("size.note (which script)")
            if r.get("mass_g") is not None and not z.get("note"): no.append("size.note (why this mass)")
            if no: s.refuse(M,"","record",f"kind {i} lacks "+", ".join(no))
            if "squeezed" in r:
                no=seal_row(r["squeezed"]) or (None if (M,i) in L.seals else "has a 'squeezed' row but is not on the soft list as made to be squeezed")
                if no: s.refuse(M,"","squeeze",f"{M}/{i}: {no}")
                s.seal[M,i]=None if no or "not" in r["squeezed"] else r["squeezed"]
                if not no and "not" in r["squeezed"]: s.noseal[f"{M}/{i}"]=str(r["squeezed"]["not"])
        if "soldered" in J:
            z=J["soldered"] if isinstance(J["soldered"],dict) else {}; mm=z.get("mm")
            if not isinstance(mm,(int,float)) or not 0<mm<=.1 or not str(z.get("by") or "").strip(): s.refuse(M,"","fits",'"soldered" needs mm (more than 0, up to 0.1) and by (who says so)')
            else: s.solder[M]=float(mm)
        for n,h in enumerate(J.get("holds",[]) or []):                       # what a hook, latch, circlip .. keeps from coming out
            if isinstance(h,dict) and "nothing" in h:                            # a kind that only sounds like a holder
                if tuple(str(h.get("by") or "").split("/",1)) in L.kinds and str(h["nothing"] or "").strip(): s.nohold.add(h["by"])
                else: s.refuse(M,"","holds",f"holds[{n}]: 'nothing' needs the kind (by) and why it holds nothing")
                continue
            h=h if isinstance(h,dict) else {}; no=[]; o=h.get("out"); z=h.get("spring"); by=str(h.get("by") or "")
            if h.get("how") not in HOW: no.append(f"how (one of {', '.join(HOW)})")
            if not isinstance(h.get("held"),list) or not h["held"]: no.append("held (a list of pieces, or bench:name)")
            if tuple(by.split("/",1)) not in L.kinds: no.append("by (the kind that stops it)")
            vec=lambda v:isinstance(v,list) and len(v)==3 and all(isinstance(q,(int,float)) for q in v) and any(v)
            if not vec(o): no.append("out ([x,y,z], the way it would come out)")
            if not isinstance(z,dict) or not (vec(z.get("pushes")) and z.get("piece") in ("held","by") or z.get("pushes") in("inward","outward","none") and str(z.get("why") or "").strip()): no.append('spring ({"piece":"held" or "by","pushes":[x,y,z]}: which way does the spring push it; or {"pushes":"inward", "outward" or "none","why":".."})')
            if no: s.refuse(M,"","holds",f"holds[{n}] {h.get('held')} by {by or '?'} lacks "+"; ".join(no))
            else: s.holds.append((M,n,h))
        for f in J.get("fits",[]):
            a,b=str(f.get("a","")),str(f.get("b","")); lost=[q for q in(a,b) if tuple(q.split("/",1)) not in L.kinds]; mx=f.get("max_mm3")
            if lost: s.refuse(M,"","fits",f"fit names no kind: {', '.join(lost)}"); continue
            if f.get("kind") not in KINDS or not isinstance(mx,(int,float)) or mx<=0 or not str(f.get("why") or "").strip(): s.refuse(M,"","fits",f"fit {a} | {b}: kind (one of {', '.join(KINDS)}), max_mm3 and why are required"); continue
            k=tuple(sorted((a,b))); old=s.fits.get(k)
            if old and (old[0]!=f["kind"] or abs(old[1]-mx)>1e-6): s.refuse(M,"","fits",f"fit {a} | {b} is declared twice and differently; the smaller one counts")
            if not old or mx<old[1]: s.fits[k]=(f["kind"],float(mx))
            if "squeeze" in f:
                z=f["squeeze"] if isinstance(f["squeeze"],dict) else {}; mm=z.get("mm"); by=str(z.get("by") or "").strip(); limp=[q for q in(a,b) if tuple(q.split("/",1)) in L.soft]
                if not isinstance(mm,(int,float)) or mm<=0 or not by or len(limp)!=1: s.refuse(M,"","squeeze",f"fit {a} | {b}: squeeze needs mm (more than 0) and by (who says so), between one soft kind and one stiff one")
                elif s.squeeze.setdefault(k,(float(mm),by))[0]!=float(mm): s.refuse(M,"","squeeze",f"fit {a} | {b}: two different squeezes are declared")
        s.jigs(M,J); [s.take(M,t) for t in J["steps"]]
    def jigs(s,M,J):
        for n,t in (J.get("tools") or {}).items():
            try:
                def one(q):
                    m=m3.Manifold.cube([float(x) for x in q["box"]],True) if "box" in q else m3.Manifold.cylinder(float(q["cylinder"][1]),float(q["cylinder"][0]),-1.,64,True); a=q.get("turn",(0,0,0)); return m.rotate([float(x) for x in a]).translate([float(x) for x in q["at"]])
                m=one(t["solids"][0])
                for q in t["solids"][1:]: m+=one(q)
                for q in t.get("minus",[]): m-=one(q)
                q=m.to_mesh(); assert m.volume()>0; k=("tool",n); L.shape(k,np.asarray(q.vert_properties)[:,:3].astype(float),np.asarray(q.tri_verts).astype(np.int32)); L.mat[k]="tool"; s.tools[n]=(M,L.put(k,0,np.eye(3,4)))
            except Exception as e: s.refuse(M,"","record",f"tool '{n}' has no readable shape ({type(e).__name__}); see the head of prove.py")
    def take(s,M,t):
        i=t.get("id")
        if not i or i in s.steps: s.refuse(M,i or "?","record","step without an id, or id used twice"); return
        t=dict(t,M=M); s.steps[i]=t; w=t.get("way","straight"); act="move" in t or "remove" in t
        if not t.get("bench"): s.refuse(M,i,"record","no bench"); t["bench"]="?"
        if w not in JUDGED+BYREASON: s.refuse(M,i,"record",f"way '{w}' is not one of {', '.join(JUDGED+BYREASON)}")
        if w in BYREASON and not str(t.get("because") or "").strip(): s.refuse(M,i,"no reason",f"way '{w}' is judged by its reason, and there is none")
        no=[q for q in(("why",) if act else ("hand","why","source")) if not str(t.get(q) or "").strip()]
        if no: s.refuse(M,i,"record","lacks "+", ".join(no))
        q=t.get("tool")
        if q and not (isinstance(q,dict) and all(isinstance(q.get(x),(int,float)) and q[x]>0 for x in "dl")): s.refuse(M,i,"record","tool without d and l: its room cannot be tested"); t["tool"]=None
        if t["bench"]=="leg" and not s.main: t["bench"]=f"leg ({M} alone)"
        s.bench.setdefault(t["bench"],[]).append(i)
    def pieces(s,M,step,a):
        if a.startswith("tool:"):
            if a[5:] in s.tools: return [s.tools[a[5:]][1]]
            s.refuse(M,step,"names",f"'{a}' is not drawn under \"tools\""); return []
        m=re.fullmatch(r"([^/\[\]]+)/([^\[\]]+)(?:\[(-?\d*)(:?)(-?\d*)\])?",a.strip()); at=L.at.get((m[1],m[2])) if m else None
        if not at: s.refuse(M,step,"names",f"'{a}' names no piece in v2/out"); return []
        if m[3] is None: return list(at)
        try: r=at[slice(int(m[3]) if m[3] else None,int(m[5]) if m[5] else None)] if m[4] else [at[int(m[3])]]
        except (IndexError,ValueError): r=[]
        if not r or (m[4] and m[5] and int(m[5])>len(at)): s.refuse(M,step,"names",f"'{a}' asks for pieces that are not there: there are {len(at)}")
        return r
    def moved(s,I,A,note):
        """the same pieces standing elsewhere; back in their own place (0.001 mm) they are themselves again"""
        out=[]
        for i in I:
            p=L.P[i]; k=p["k"]; T=mul(A,p["T"]); own=L.at[k][p["n"]] if k in L.at else None
            if own is not None and abs(L.H[k][2]@(T-L.P[own]["T"])[:,:3].T+(T-L.P[own]["T"])[:,3]).max()<1e-3: out.append(own)
            else: out.append(L.put(k,p["n"],T,note))
        return out
    def run(s):
        """makes every bench by its steps. moves: dict(step, body, H=(list, n): what is there already, d, way ..)"""
        s.moves=[]; s.done={}; s.used={}; s.where={}; s.count=collections.Counter(); s.swings=[]; s.loose=[]; s.after={}; busy=[]; s.meet=collections.defaultdict(set); ids=list(s.bench); s.called=[]
        if s.main:
            for t in s.main.get("steps",[]): s.called+=s.span(t) if "do" in t else [t["id"]] if t.get("id") in s.steps else []
        def together(new,here):                                         # pieces that stand there only for a while meet only what is there then
            odd=lambda i:i>=L.N or i in s.meet
            for i in new:
                if odd(i): s.meet[i].update(here); s.meet[i].update(new)
            for q in here:
                if odd(q): s.meet[q].update(new)
        def make(b):
            if b in s.done: return s.done[b]
            if b in busy: s.refuse(s.steps[s.bench[b][0]]["M"],"","bench",f"bench '{b}' needs itself"); return []
            busy.append(b); here=[]; ids=list(s.bench[b])
            if b=="leg" and s.main: [s.refuse(s.steps[x]["M"],x,"bench","step on the leg that order/main.json does not call (main says {\"do\": \"step id\"} or {\"do\": \"first..last\"})") for x in ids if x not in s.called]; ids=s.called
            for x in ids:
                t=s.steps[x]; M=t["M"]; w=t.get("way","straight"); al=t.get("along"); own=t.get("along_own"); body=[]; n0=len(here); tails=set()
                def stand(B,n):                                          # comes in turned, or beside its place
                    try:
                        z=t.get("turned"); g=z and z["deg"]; g=g[n] if isinstance(g,list) else g; B=s.moved(B,along_path(("turn",z["pivot"],z["axis"],float(g),float(z.get("lead",0))),1)," (turned)") if z and g else B; z=t.get("offset")
                        return s.moved(B,along_path(("slide",z[n] if isinstance(z[0],list) else z),1)," (beside its place)") if z else B
                    except (KeyError,IndexError,TypeError,ValueError): s.refuse(M,x,"record","turned needs pivot, axis and deg; offset needs [x,y,z]; as lists, one for each body"); return B
                if "remove" in t:
                    I=[i for i in s.pieces(M,x,t["remove"]) if i>=L.N]; k=L.P[I[0]]["k"] if I else None; I=[i for i in here if L.P[i]["k"]==k]
                    if not I: s.refuse(M,x,"names",f"{t['remove']}: not there, or no tool"); continue
                    here=[i for i in here if i not in I]; d=None if al is None else -np.array(al,float)
                    if d is None and w in JUDGED: s.refuse(M,x,"record",f"{t['remove']}: needs along, its way out")
                    s.moves.append(dict(step=x,M=M,bench=b,body=I,name=t["remove"]+" (out)",H=(here,len(here)),d=d,way=w,tool=None,tails=set(),n0=len(here),last=False,t=t)); s.loose.append((M,x,here,len(here),True,set())); s.count[I[0]]=-9; s.after[x]=(here,len(here)); continue
                if "move" in t:
                    names=t["move"] if isinstance(t["move"],list) else [t["move"]]; I=[]; bench=len(names)==1 and names[0].startswith("bench:")
                    stay=[]
                    if bench:
                        I=[s.where.get(names[0][6:]) or []]
                        if "stays" in t:                                  # pieces of this bench that lie still while the rest of it moves: they are judged like everything else that stands there
                            z=t["stays"] if isinstance(t["stays"],dict) else {}; Q=[(q,[i for i in I[0] for p in s.pieces(M,x,q) if (L.P[i]["k"],L.P[i]["n"])==(L.P[p]["k"],L.P[p]["n"])]) for q in z.get("pieces") or []]; stay=[i for _,p in Q for i in p]
                            if not stay or not all(p for _,p in Q) or not str(z.get("because") or "").strip() or set(stay)>=set(I[0]): s.refuse(M,x,"record",f"stays needs pieces of {names[0]}, not all of them, and because")
                            else: I=[[i for i in I[0] if i not in stay]]; s.stays.append((x,[L.name(i) for i in stay],str(z["because"])))
                    elif "stays" in t: s.refuse(M,x,"record","stays is only for a whole bench: name the pieces that move"); continue
                    else:
                        for q in names:
                            for z in s.pieces(M,x,q): I.append([i for i in here if L.P[i]["k"]==L.P[z]["k"] and L.P[i]["n"]==L.P[z]["n"]])
                    if not I or not all(I) or not {i for B in I for i in B}<=set(here): s.refuse(M,x,"names",f"{', '.join(names)}: does not stand on bench '{b}' now"); continue
                    try:
                        if "by" in t: V3=t["by"] if isinstance(t["by"][0],list) else [t["by"]]; path=[("slide",tuple(float(z) for z in v)) for v in V3]; assert all(len(v[1])==3 and any(v[1]) for v in path)
                        else: g=t["deg"] if isinstance(t["deg"],list) else [t["deg"]]; path=[("turn",tuple(float(z) for z in t["pivot"]),tuple(float(z) for z in t["axis"]),float(v),float(t.get("lead",0))) for v in g]; assert all(len(v[1])==len(v[2])==3 and any(v[2]) and v[3] for v in path)
                        home=t.get("way")=="turns" and "by" in t
                        if home: path=path*len(I) if len(path)==1 else path  # screws go home one after the other
                        elif len(path)==1: I=[[i for B in I for i in B]]           # one path: all of them together, stiff. A list: one after the other
                        assert len(path)==len(I)
                    except Exception: s.refuse(M,x,"record","a move needs pivot [x,y,z], axis [x,y,z] and deg, or by [x,y,z]; as a list, one deg or by for each piece"); continue
                    soft=set()
                    for q in (t.get("tails") or {}).get("pieces",[]): soft|={i for i in here for z in s.pieces(M,x,q) if L.P[i]["k"]==L.P[z]["k"] and L.P[i]["n"]==L.P[z]["n"] and ((L.P[i]["k"] in L.soft) or gives(L.P[i]["k"],s.J))}
                    for q in (t.get("tails") or {}).get("pieces",[]): [s.refuse(M,x,"tails",f"{L.name(i)} is {L.mat[L.P[i]['k']]}: only soft things may be tied back, or a spring as far as the flex in its row") for i in s.pieces(M,x,q) if L.P[i]["k"] not in L.soft and not gives(L.P[i]["k"],s.J)]
                    for B,q in zip(I,path):
                        J=s.moved(B,along_path(q,1)," (swung)" if bench else " (beside its place)"); rest=[i for i in here if i not in set(B)]; s.pressed+=[(x,M,i,B,q) for i in rest if i in soft and L.P[i]["k"] not in L.soft]; s.swings.append(dict(step=x,M=M,I=B,J=J,rest=rest,q=q,name=names[0] if bench or len(I)==1 else L.name(B[0]),soft=soft,skip=set())); together(J,[i for i in rest if not(i in stay and i in soft)]); here=rest+J      # what stays and is tied back folds: how it lies beside the moved bench is not judged
                        if home:
                            a=L.kind(B[0]); pr={i for i in rest if s.fits.get(tuple(sorted((a,L.kind(i)))),("",))[0]=="thread"}; ax=unit(L.P[B[0]]["T"][:,2]); v=np.array(q[1]); no=None
                            if not FASTENER.search(L.P[B[0]]["k"][1]) or not pr: no="only a screw with a declared thread partner on this bench can be turned home"
                            elif np.linalg.norm(v-ax*(v@ax))>.01*np.linalg.norm(v): no=f"turned home beside its own axis: by {list(q[1])}, axis {np.round(ax,3).tolist()}"
                            elif not t.get("tool"): no="needs the tool that turns it"
                            if no: s.refuse(M,x,"turned home",f"{L.name(J[0])}: {no}"); continue
                            s.swings[-1]["skip"]=pr; s.moves.append(dict(step=x,M=M,bench=b,body=J,start=B,only=pr,name=L.name(J[0])+" (turned home)",H=(rest,len(rest)),d=v,way="turns",tool=t["tool"],tails=soft,n0=len(rest),last=False,t=t))
                    if bench: s.where[names[0][6:]]=J+stay
                    s.after[x]=(here,len(here)); s.loose.append((M,x,here,len(here),bench,{i for z in s.swings if z["step"]==x for i in z["J"]})); continue
                for q in t.get("add",[]):
                    if q.startswith("bench:"):
                        c=q[6:]
                        if c not in s.bench: s.refuse(M,x,"bench",f"bench '{c}' has no steps"); continue
                        if c in s.used: s.refuse(M,x,"twice",f"bench '{c}' already went in at {s.used[c]}"); continue
                        s.used[c]=x; B=stand(list(make(c)),0); s.where[c]=B; B and body.append((q,B))
                    else: I=s.pieces(M,x,q); s.count.update(I); body+=[(L.name(i),stand([i],n)) for n,i in enumerate(I,len(body))]
                for q in (t.get("tails") or {}).get("pieces",[]):
                    p=s.pieces(M,x,q); hard=[i for i in p if not (L.P[i]["k"] in L.soft) and not gives(L.P[i]["k"],s.J)]; tails|=set(p)-set(hard); s.pressed+=[(x,M,i,[z for _,B in body for z in B if z!=i],None) for i in p if i not in hard and L.P[i]["k"] not in L.soft]
                    if hard: s.refuse(M,x,"tails",f"{q} is {L.mat[L.P[hard[0]]['k']]}: only soft things may be tied back, or a spring as far as the flex in its row")
                if tails and not str(t["tails"].get("because") or "").strip(): s.refuse(M,x,"no reason","tails without because")
                if not body: s.refuse(M,x,"names","this step adds nothing"); continue
                for m,(nm,B) in enumerate(body):
                    d=None
                    try:
                        if own is not None and len(B)==1: d=L.P[B[0]]["T"][:,:3]@np.array(own,float)
                        elif al is not None: d=np.array(al[m] if isinstance(al[0],(list,tuple)) else al,float)
                        if d is not None and not (d.shape==(3,) and np.linalg.norm(d)>1e-6): raise ValueError
                    except Exception: s.refuse(M,x,"record",f"along must be [x,y,z], or one [x,y,z] for each of the {len(body)} bodies"); d=None
                    together(B,here); s.moves.append(dict(step=x,M=M,bench=b,body=B,name=nm,H=(here,len(here)),d=d,way=w,tool=t.get("tool"),tails=tails,n0=n0,last=m==len(body)-1,t=t))
                    if w in JUDGED and d is None and here: s.refuse(M,x,"record",f"{nm}: way '{w}' needs along")
                    here.extend(B); s.after[x]=(here,len(here))          # the list only grows: earlier moves remember how long it was
            for i in here:
                if L.P[i]["k"][0]=="tool" and b=="leg": s.refuse(s.tools[L.P[i]["k"][1]][0],"","tool left inside",f"'{L.P[i]['k'][1]}' is still in the leg at the end")
                elif i>=L.N and b!="leg" and L.P[i]["note"].endswith("(beside its place)") and s.waits(i,b): pass      # brought home later, on the leg; if it is not, the end of the leg says so
                elif i>=L.N and (b=="leg" or L.P[i]["note"].endswith("(beside its place)")): s.refuse(L.P[i]["k"][0],"","not in place",f"{L.name(i)} does not end where v2/out has it")
            busy.pop(); s.done[b]=here; return here
        for b in ids: make(b)
        L.ready()
    def waits(s,i,b):
        """does the step that put piece i beside its place on bench b say that it is held until a later step on another bench, and does that step move this very piece?"""
        for x in s.bench[b]:
            t=s.steps[x]; u=(t.get("held") or {}).get("until") if isinstance(t.get("held"),dict) else None; v=s.steps.get(u)
            if v and v.get("bench")!=b and "move" in v and "offset" in t:
                same=lambda names:any(L.P[z]["k"]==L.P[i]["k"] and L.P[z]["n"]==L.P[i]["n"] for q in names if not q.startswith("bench:") for z in s.pieces(t["M"],x,q))
                if same(t.get("add",[])) and same(v["move"] if isinstance(v["move"],list) else [v["move"]]): return True
        return False
    def span(s,t):
        a,_,b=t["do"].partition(".."); I=list(s.steps)
        if a not in s.steps or (b and b not in s.steps): s.refuse("main",t.get("id",""),"names",f"no step {t['do']}"); return []
        return I[I.index(a):I.index(b or a)+1]
# ------------------------------------------------------------------ many processes, remembered verdicts
def _go(a):
    f,X=a; out=[]
    for k,x in X: t=time.time(); v=f(x); out.append((k,v,time.time()-t))
    return out
def _nth(a): return a[1],a[0](a[2])
class NoVerdict(Exception): pass
ASKED=[0,0]                                                               # looks asked and answered in this run
def workers(j):
    """not multiprocessing.Pool: that one waits for ever when a worker is killed, this one says so"""
    from concurrent.futures import ProcessPoolExecutor
    return ProcessPoolExecutor(j,mp_context=mp.get_context("fork"))
def answers(pool,f,T):
    from concurrent.futures import as_completed; from concurrent.futures.process import BrokenProcessPool; n=0
    try:
        for q in as_completed([pool.submit(f,t) for t in T]): yield q.result(); n+=1
    except BrokenProcessPool: raise NoVerdict(f"a worker process was killed from outside, most often because the memory was full: {len(T)} lots of work asked, {n} answered") from None
def shared(f,A,keys,j,cost=lambda a:1):
    """f over A, in processes; verdicts already known by key are not made again"""
    todo={}; [todo.setdefault(k,a) for a,k in zip(A,keys) if k not in KNOWN]; T=sorted(todo.items(),key=lambda q:-cost(q[1]))
    if len(T)>24 and j>1:
        n=max(1,min(24,len(T)//(j*24))); few=T[:16*j]; rest=T[16*j:]; t0=said=time.time(); took=[]      # the dearest one by one and first, the others in small lots
        with workers(j) as pool:
            for X in answers(pool,_go,[(f,[t]) for t in few]+[(f,rest[i:i+n]) for i in range(0,len(rest),n)]):
                for k,v,t in X: KNOWN[k]=v; SEEN.add(k); took.append(t)
                if time.time()-SAVED[0]>60: save()
                if time.time()-said>30: said=time.time(); print(f"    {f.__name__}: {len(took)} of {len(T)}, {said-t0:.0f} s",flush=True)
        w=time.time()-t0
        if w>5: print(f"    {f.__name__}: {len(T)} made in {w:.0f} s by {j}; {sum(took)/w/j:.0%} busy, the slowest one {max(took):.1f} s",flush=True)
    else:
        for k,a in T: KNOWN[k]=f(a); SEEN.add(k)
    USED.update(keys); FRESH[0]+=len(T); got=sum(k in KNOWN for k in keys); ASKED[0]+=len(keys); ASKED[1]+=got
    if got!=len(keys): raise NoVerdict(f"{f.__name__}: {len(keys)} looks asked, {got} answered")
    return [KNOWN[k] for k in keys]
def many(f,X,j):
    """f over X in processes, nothing remembered"""
    if j<2 or len(X)<24: return [f(x) for x in X]
    with workers(j) as pool: Y=dict(answers(pool,_nth,[(f,n,x) for n,x in enumerate(X)]))
    if len(Y)!=len(X): raise NoVerdict(f"{f.__name__}: {len(X)} looks asked, {len(Y)} answered")
    return [Y[n] for n in range(len(X))]
SEEN=set(); SAVED=[time.time(),""]
def save():
    """adds this run's verdicts to the file; somebody else may have written it meanwhile"""
    import fcntl
    with open(SAVED[1]+".lock","w") as l:
        fcntl.flock(l,fcntl.LOCK_EX); old=known(SAVED[1]); old.update({k:KNOWN[k] for k in SEEN}); t=SAVED[1]+".tmp"; pickle.dump(old,open(t,"wb")); os.replace(t,SAVED[1])
    SEEN.clear(); SAVED[0]=time.time()
def key(*a): return hashlib.md5(VERSION.encode()+b"|".join(x if isinstance(x,bytes) else repr(x).encode() for x in a)).digest()
def meets(I,g,ok=lambda a,b:True):
    """pairs in I whose boxes come within g"""
    lo,hi=L.lo,L.hi; I=np.array(sorted(I),int); o=I[np.argsort(lo[I,2])]; out=[]
    for n,i in enumerate(o):
        r=o[n+1:]; r=r[:np.searchsorted(lo[r,2],hi[i,2]+g,"right")]; r=r[((lo[r]-g<=hi[i])&(hi[r]+g>=lo[i])).all(1)]; out+=[(min(i,q),max(i,q)) for q in r.tolist() if ok(int(i),q)]
    return [(int(a),int(b)) for a,b in out]
def prove(O,mods,j,say=print):
    t0=time.time(); O.run(); R={}; whole=O.main is not None and set(mods)>=set(O.J); here=lambda m:m["H"][0][:m["H"][1]]; mine=lambda I:any(L.P[i]["k"][0] in mods for i in I)
    mv=O.moves if whole else [m for m in O.moves if m["M"] in mods or mine(m["body"])]; used={i for m in mv for i in m["body"]}; [used.update(l[:n]) for l,n in {id(m["H"][0]):(m["H"][0],max(q["H"][1] for q in mv if q["H"][0] is m["H"][0])) for m in mv}.values()] if len(mv) else 0
    sw=[q for q in O.swings if whole or q["M"] in mods or mine(q["I"])]; [used.update(q["J"]+q["rest"]) for q in sw]
    # once and only once; every bench ends in the leg
    for i in range(L.N):
        M=L.P[i]["k"][0]
        if M in mods and M in O.J and O.count[i]!=1: O.refuse(M,"","missing" if not O.count[i] else "twice",f"{L.name(i)} arrives {O.count[i]} times")
    for b in O.bench:
        M=O.steps[O.bench[b][0]]["M"]
        if b!="leg" and b not in O.used and O.main: O.refuse(M,"","bench",f"bench '{b}' never goes into anything")
    if whole: leg=O.done.get("leg",[]); f=lambda I:collections.Counter((L.P[i]["k"],L.P[i]["n"],L.P[i]["sig"]) for i in I); R["equal"]=f(leg)==f(range(L.N)); R["leg"]=len(leg); R["equal"] or O.refuse("main","","missing",f"the finished leg holds {len(leg)} pieces and is not v2/out ({L.N}), piece for piece")
    for M,t in L.bad:
        if M in mods: O.refuse(M,"","mesh",t)
    # at rest
    ok=lambda a,b:(a<L.N or b in O.meet[a]) and (b<L.N or a in O.meet[b]); Q=meets(used,TOUCH+.05,ok); sig=lambda i:L.P[i]["sig"]
    V=dict(zip(Q,shared(at_rest,Q,[key("rest",sig(a),sig(b)) for a,b in Q],j,lambda q:sum(len(L.G[L.P[i]["k"]][1]) for i in q)))); say(f"  {len(Q)} pairs at rest, {time.time()-t0:.0f} s",flush=True)
    rest=lambda i,q:V.get((min(i,q),max(i,q)),-1.); fit=lambda i,q:O.fits.get(tuple(sorted((L.kind(i),L.kind(q))))); S={}; openm=set()
    def fine(i,q):                                                       # 0: nothing is excused, so an overlap nobody declares blocks even below 0.5 mm3 if it is wide and deep enough to be real. 1: only the overlap at rest. 2: a rim (thread, press) may also be passed through. 3: a soft lip too
        v=rest(i,q); f=fit(i,q)
        if v is None or v<=0 or (v>MIN and f is None) or (f is not None and v>f[1]*1.001): return 0
        return 0 if f is None else {"thread":2,"press":2,"soft":3}.get(f[0],1)
    for (a,b),v in V.items():
        if v is None: openm|={L.kind(i) for i in(a,b) if own_solid(L.P[i]["k"]) is None}; continue
        if v>MIN and not fine(a,b): f=fit(a,b); q=S.setdefault((L.kind(a)+L.P[a]["note"],L.kind(b)+L.P[b]["note"]),[0,0.,f]); q[0]+=1; q[1]=max(q[1],v)
    # what is made to be squeezed: is it drawn squeezed as far as its owner says? each piece by itself, at the place where it is squeezed most by that kind
    lim=lambda i:L.P[i]["k"] in L.soft; D_=[(a,b) if lim(a) else (b,a) for (a,b),v in V.items() if v is not None and v>1e-4 and a<L.N and b<L.N and lim(a)!=lim(b) and (L.P[a]["k"] in L.seals or L.P[b]["k"] in L.seals or tuple(sorted((L.kind(a),L.kind(b)))) in O.squeeze)]
    deep=collections.defaultdict(lambda:collections.defaultdict(float)); R["squeeze"]=[]
    for (i,q),x in zip(D_,shared(job_deep,D_,[key("deep1",sig(i),sig(q)) for i,q in D_],j,lambda a:sum(len(L.G[L.P[i]["k"]][1]) for i in a))):
        if x is not None: z=deep[tuple(sorted((L.kind(i),L.kind(q))))]; z[i]=max(z[i],x)
    wet={q for k,x in deep.items() if max(x.values())>.05 for q in k}|{q for k in O.squeeze for q in k}|{"/".join(k) for k in O.seal}
    G_=[(i,q) for (a,b),v in V.items() if v is None or v>=0 for i,q in((a,b),(b,a)) if i<L.N and q<L.N and O.seal.get(L.P[i]["k"]) and L.kind(q) in O.seal[L.P[i]["k"]]["between"]]; near=collections.defaultdict(lambda:9.); blind=set()
    for (i,q),x in zip(G_,shared(job_gap,G_,[key("gap1",sig(i),sig(q)) for i,q in G_],j)):
        if x is None: blind.add(i)
        else: near[i,L.kind(q)]=min(near[i,L.kind(q)],x)
    # springs that a step presses together: no farther than their own row says
    def near_(i,I,q):                                                    # only what comes near the spring on that way
        Q=[along_path(q,v) for v in np.linspace(0,1,17)] if q else [np.eye(3,4)]; g=1.+(max(np.linalg.norm(np.diff([L.box[z]@M[:,:3].T+M[:,3] for M in Q],axis=0),axis=-1).max() for z in I) if q and I else 0.)
        return tuple(z for z in I if any((C.min(0)-g<=L.hi[i]).all() and (C.max(0)+g>=L.lo[i]).all() for M in Q for C in[L.box[z]@M[:,:3].T+M[:,3]]))
    def axis_(i):                                                        # of a coil spring: the one of its own directions in which it is as long as its row says
        k=L.P[i]["k"]; c=((O.J.get(k[0]) or {}).get("kinds",{}).get(k[1]) or {}).get("flex",{}).get("coil"); return tuple(np.round(unit(L.P[i]["T"][:,int(np.abs(np.ptp(L.G[k][0],0)-c["free"]).argmin())]),6).tolist()) if isinstance(c,dict) else None
    P_=[(n,(i,near_(i,I,q),q,axis_(i))) for n,(x,M,i,I,q) in enumerate(O.pressed) if whole or M in mods]; R["pressed"]=[]; far=collections.defaultdict(float); dark=set()
    for (n,_),v in zip(P_,shared(job_press,[q for _,q in P_],[key("press3",sig(a),"|",*[sig(b) for b in B],q,ax_) for _,(a,B,q,ax_) in P_],j)):
        if v is None: dark.add(n)
        else: far[n]=v
    for n,(x,M,i,I,_) in enumerate(O.pressed):
        if not(whole or M in mods): continue
        mm=gives(L.P[i]["k"],O.J); R["pressed"].append((x,L.name(i),far[n],mm)); (n in dark or far[n]>mm+.02) and O.refuse(M,x,"tails",f"{L.name(i)}: "+("a mesh is not closed, not judged" if n in dark else f"is pressed {far[n]:.2f} mm together, its row lets it give {mm:g}"))
    # hooks, latches, circlips: push what they hold out of the finished leg, the holder in its drawn place
    R["holds"]=[]; T_=[]
    for M,n,h in O.holds:
        if M not in mods: continue
        I=[]; [I.extend(O.done.get(q[6:],[]) if q.startswith("bench:") else O.pieces(M,"",q)) for q in h["held"]]; I=sorted({i for i in I if i<L.N}); B=[i for i in L.at[tuple(h["by"].split("/",1))] if i not in I]
        if not I or not B: O.refuse(M,"","holds",f"holds[{n}]: {h['held']} by {h['by']}: nothing there to push, or it is held by itself"); continue
        z=h["spring"]; e=(unit(np.array(z["pushes"],float))*.2).tolist() if isinstance(z["pushes"],list) else None; T_.append((M,n,h,[(tuple(I),tuple(B),tuple(map(float,h["out"])),x,z.get("piece")) for x in([None]+([e,[-q for q in e]] if e else []))]))
    X_=iter(shared(job_hold,[a for q in T_ for a in q[3]],[key("hold1",*[sig(i) for i in a[0]],"|",*[sig(i) for i in a[1]],a[2:]) for q in T_ for a in q[3]],j))
    for M,n,h,Z in T_:
        x=[next(X_) for _ in Z]; t=f"{', '.join(h['held'])} held by {h['by']} ({h['how']})"; w=str(h.get("reason") or "").strip(); no=None; free=False
        if any(q is None for q in x): O.refuse(M,"","holds",t+": a mesh is not closed, not judged"); continue
        go,area,deep_=x[0]; free=go=="free"
        if free: no=f"goes {PLAY:g} mm along {h['out']} and strikes nothing"
        elif deep_<BEHIND: no=f"strikes after {go:.2f} mm, but the holder stands only {deep_:.2f} mm behind it ({area:.1f} mm2)"
        R["holds"].append(dict(section=M,held=h["held"],by=h["by"],how=h["how"],strikes_mm=None if free else round(go,2),behind_mm=round(deep_,2),area_mm2=round(area,1),spring=h["spring"],reason=w or None,refused=bool(no and not w)))
        if no and not w: O.refuse(M,"","holds",f"{t}: {no}")
        if len(x)==3 and not x[1][2]>x[2][2]+1e-3: O.refuse(M,"","holds",f"{t}: its spring pushes it away or does nothing: {x[1][2]:.2f} mm deep when pushed 0.2 mm that way, {x[2][2]:.2f} mm the other way")
        if h["how"] in("circlip","clip"):                                    # it stops something, but does it stay in its own groove?
            own={L.kind(i) for _,_,g in O.holds for q in g["held"] for i in(O.done.get(q[6:],[]) if q.startswith("bench:") else L.at.get(tuple(q.split("[")[0].split("/",1)),[])) if i<L.N}
            if h["by"] not in own and not any(h["by"] in k and f_[0]!="soft" for k,f_ in O.fits.items()): O.refuse(M,"","holds",f"{t}: and what holds {h['by']} itself? a second line, with it as what is held")
    said={q for _,_,h in O.holds for q in[h["by"],*[p.split("[")[0] for p in h["held"]]]}; R["grips"]=sorted("/".join(k) for k in {L.P[i]["k"] for i in used if i<L.N} if k[0] in mods and GRIP.search(k[1]) and not re.search("screw|rivet|_pin$|mark|insert",k[1]) and "/".join(k) not in said and "/".join(k) not in O.nohold and k not in L.soft)
    R["seals"]=[]
    for k,z in sorted(O.seal.items()):
        gone=["/".join(q) for q in[k,*(tuple(q.split("/",1)) for q in(z or {}).get("between",[]))] if not L.at.get(q)]
        if gone:                                                             # no solid of it here: another section's business, or a row about something that is not drawn
            if k[0] in mods and any(q.split("/")[0]==k[0] or q.split("/")[0] in mods for q in gone): O.refuse(k[0],"","squeeze",f"{'/'.join(k)}: has a 'squeezed' row, but there is no solid of {' and '.join(gone)}")
            continue
        I=[i for i in L.at[k] if i in set(used)]
        if not z or not I or not all(set(L.at[tuple(q.split("/",1))])&set(used) for q in z["between"]): continue
        far={q:max(near[i,q] for i in I) for q in z["between"]}; no=[f"{q} by {x:.2f} mm" if x<.5 else q for q,x in far.items() if x>.05]; R["seals"].append(dict(kind="/".join(k),**z,touches=not no))
        if no or blind&set(I): O.refuse(k[0],"","squeeze",f"{'/'.join(k)}: "+(f"is to be squeezed between two faces but does not touch {' and '.join(no)}" if no else "its mesh is not closed, so its faces are not judged"))
    R["noseal"]={k:v for k,v in O.noseal.items() if k.split("/")[0] in mods}; R["dry"]=sorted("/".join(k) for k in {L.P[i]["k"] for i in used if i<L.N}&L.seals if k[0] in mods and "/".join(k) not in wet)
    for k in sorted(set(deep)|{k for k in O.squeeze if all(L.at.get(tuple(q.split("/",1))) and set(L.at[tuple(q.split("/",1))])<=set(used) for q in k)}):
        x=deep.get(k,{}); n=next(q for q in k if tuple(q.split("/",1)) in L.soft); X=sorted(x.get(i,0.) for i in L.at[tuple(n.split("/",1))]) if k in O.squeeze else sorted(x.values()); who=O.squeeze.get(k); how=f"{X[0]:.2f}"+(f" to {X[-1]:.2f}" if X[-1]-X[0]>.005 else ""); M={q.split("/")[0] for q in k}; no=None
        if who is None: no=f"is drawn squeezed {how} mm deep, and nobody says how far it should be: 'squeeze' in the fit" if X[-1]>.05 else None
        elif max(abs(q-who[0]) for q in X)>max(.05,.2*who[0]): no=f"is drawn squeezed {how} mm deep, but {who[1]} says {who[0]:g}"
        R["squeeze"].append(dict(pair=list(k),drawn_mm=[round(X[0],3),round(X[-1],3)],declared_mm=who and who[0],by=who and who[1],refused=no is not None)); no and [O.refuse(m,"","squeeze",f"{n} in {k[0] if k[1]==n else k[1]}: {no}") for m in sorted(M&set(mods) or M)]
    for (a,b),(n,v,f) in sorted(S.items(),key=lambda q:-q[1][1]):
        M={q.split("/")[0] for q in(a,b)}; [O.refuse(m,"","share space",f"{a} | {b}: {v:.2f} mm3 (x{n}), "+(f"declared {f[0]} up to {f[1]:g}" if f else "not declared")) for m in sorted(M&set(mods) or M)]
    for k in sorted(openm): O.refuse(k.split("/")[0],"","unjudged",f"{k}: the mesh is not closed; its overlaps and contacts were not judged")
    # moves by reason: soft, or made in place by that very process; balls of a closed track; stiff pieces that spring or are bent by a stated amount (those are swept); all others are refused
    why=collections.defaultdict(list)
    for m in mv:
        w=m["way"]
        if w not in BYREASON: continue
        k=L.P[m["body"][0]]["k"]; mat=L.mat[k]; fx=((O.J.get(k[0]) or {}).get("kinds",{}).get(k[1]) or {}).get("flex") if len(m["body"])==1 else None; hard=[i for i in m["body"] if not (L.P[i]["k"] in L.soft) and not re.search(GROWS[w],L.mat[L.P[i]["k"]])]
        if not hard: why["honest"].append(m); continue
        if len(m["body"])>1:
            if w in("laid","bent") and 2*len(hard)<=len(m["body"]): why["carried"].append(m); m["carry"]=hard; continue
            O.refuse(m["M"],m["step"],"stiff",f"{m['name']}: '{w}', but {len(hard)} of its {len(m['body'])} pieces are stiff ({L.name(hard[0])}): bring it straight, soft ends as tails"); m["blocked"]=True; continue
        if m["t"].get("track"):
            V_,F_=L.G[k]; z=np.ptp(V_,0); vol=abs(np.einsum("ij,ij->",V_[F_[:,0]],np.cross(V_[F_[:,1]],V_[F_[:,2]]))/6)
            if np.ptp(z)<.05*z.max() and abs(vol/(np.pi/6*z.mean()**3)-1)<.08: why["track"].append(m); continue
            O.refuse(m["M"],m["step"],"stiff",f"{m['name']}: only balls are fed into a track, and this is none"); m["blocked"]=True; continue
        if fx:
            size=float(np.max(L.hi[m["body"][0]]-L.lo[m["body"][0]])); most={"springs":.15,"stays bent":.5}.get(fx.get("how"),0)*size
            if not isinstance(fx.get("mm"),(int,float)) or not 0<fx["mm"]<=most: O.refuse(m["M"],m["step"],"stiff",f"{m['name']}: flex needs how ('springs': up to 0.15 of its size, 'stays bent': up to 0.5) and mm; here at most {most:.1f}"); m["blocked"]=True
            elif m["d"] is None and m["H"][1]: O.refuse(m["M"],m["step"],"stiff",f"{m['name']}: a stiff piece that flexes needs along: its way is swept, and only a bite up to its flex is let pass"); m["blocked"]=True
            else: m["flex"]=float(fx["mm"]); why["flex"].append(m)
            continue
        O.refuse(m["M"],m["step"],"stiff",f"{m['name']} is {mat} and cannot be '{w}': give it a straight way, an offset and a move, flex in its row, or track for the balls of a closed track"); m["blocked"]=True
    core_most=lambda i,q,dia:.04+min(max(L.e[i],L.e[q]),.0153*dia/2) if fit(i,q)[0]=="press" else min(1.,.12*dia)+.02 if fit(i,q)[0]=="thread" else min(1.,.17*dia)+.05
    # the ways, there and back
    A=[]; own=[]; tied=collections.Counter(); looked=set()
    for n,m in enumerate(mv):
        H=here(m)
        if (m["way"] not in JUDGED and not m.get("flex")) or m["d"] is None or not H: continue
        looked.add(id(m))
        if "only" in m: H=[q for q in H if q in m["only"]]
        H=np.array(H); Rb=basis(-unit(m["d"])); hb=L.box[H]@Rb.T; hl,hh=hb.min(1),hb.max(1)
        for i in m["body"]:
            if i in m["tails"]: tied[n]+=1; continue
            b=L.box[i]@Rb.T; l,h=b.min(0),b.max(0); J=H[(hl[:,:2]<h[:2]).all(1)&(hh[:,:2]>l[:2]).all(1)&(hh[:,2]>l[2])]; J=[int(q) for q in J if q not in m["tails"]]
            for c in range(0,len(J),40):                                 # a long list in pieces, so that no process sits on one move
                for tw in(0.,.541): Jc=J[c:c+40]; A.append((i,Jc,tuple(np.round(m["d"],6)),tw,[fine(i,q) for q in Jc])); own.append(n)
    K_=[key("way5",sig(a[0]),*[sig(q) for q in a[1]],a[2],a[3],a[4]) for a in A]; R["anew"]=list(dict.fromkeys(mv[n]["step"] for n,k in zip(own,K_) if k not in KNOWN))
    X=shared(job_way,A,K_,j,lambda a:len(a[1])*len(L.G[L.P[a[0]]["k"]][1])**.5); say(f"  {len(A)} looks along the ways past {sum(len(a[1]) for a in A)} pieces, {time.time()-t0:.0f} s",flush=True)
    B=collections.defaultdict(lambda:({},{})); thin=0.; allowed={}
    # verdicts are remembered by shape and place, blockers by their place in the list: the same key may come from another numbering of the pieces
    for a,n,(hit,th,core) in zip(A,own,X):
        thin=max(thin,th); m=mv[n]
        for q,wd,dp,p,w,off,band in hit:
            q=a[1][q]; f=fit(a[0],q)
            if m.get("flex") and wd<=m["flex"]: m["bite"]=max(m.get("bite",0.),wd); continue      # it gives way by as much as its row says
            if f and f[0]=="thread" and m["way"]=="turns" and a[4][a[1].index(q)]==2 and not off and wd<=band: k=(m["step"],L.kind(a[0]),L.kind(q)); allowed[k]=max(allowed.get(k,(0,0)),(wd,band)); continue      # beside the overlap of its own thread, and no wider than a thread is deep
            B[n][a[3]>0].setdefault(q,(wd,dp,p,a[0]))
        for q,c,dia in core:
            if a[4][q]<2: continue
            q=a[1][q]; f=fit(a[0],q)
            if f and f[0]=="thread" and m["way"]!="turns": B[n][0].setdefault(q,(c,0,None,a[0],"a thread, but the step does not turn"))
            most=core_most(a[0],q,dia)      # press: 0.03 of squeeze, a ray, and the chord error of a circle that size (0.35 rad steps)
            if c>most: B[n][0].setdefault(q,(c,0,None,a[0],f"the overlap is {c:.2f} mm wide right through: "+("too much to squeeze past" if f[0]=="soft" else f"the hole for this {f[0]} is missing, too small or too shallow")+f", {most:.2f} is the limit"))
    # which other ways are open to what is refused
    Z=[]; ax=[(0,0,1),(0,0,-1),(0,1,0),(0,-1,0),(1,0,0),(-1,0,0)]
    for n in B:
        m=mv[n]
        if len(m["body"])<=8 and "only" not in m: H=[q for q in here(m) if q not in m["tails"]]; Z+=[(n,d,(i,H,d,0.,[fine(i,q) for q in H])) for d in ax for i in m["body"]]
    Y=shared(job_open,[z[2] for z in Z],[key("open4",sig(z[2][0]),*[sig(q) for q in z[2][1]],z[1],z[2][4]) for z in Z],j,lambda a:len(a[1])); shut={(z[0],z[1]) for z,y in zip(Z,Y) if y}
    for n,(fw,bw) in B.items():
        m=mv[n]; W=sorted({**bw,**fw}.items(),key=lambda q:-q[1][0]); q,x=W[0]; m["blocked"]=True; op=[d for d in ax if (n,d) not in shut] if len(m["body"])<=8 and "only" not in m else None
        t=x[4] if len(x)>4 else f"bite {x[0]:.2f} mm wide"+(f", {x[1]:.1f} deep" if x[1] else "")+(f", near {x[2]}" if x[2] else "")
        O.refuse(m["M"],m["step"],"blocked",f"{m['name']} along {(np.round(unit(m['d']),2)+0.).tolist()}: {L.name(q)} is in the way"+(f" of its {L.name(x[3])}" if len(m["body"])>1 else "")+f" ({t})"+(f" (they overlap {rest(x[3],q):.2f} mm3 at rest and no fit says why)" if rest(x[3],q) and rest(x[3],q)>0 and not fit(x[3],q) else "")+(f"; also {', '.join(L.name(w[0]) for w in W[1:4])}"+(f" and {len(W)-4} more" if len(W)>4 else "") if len(W)>1 else "")+("" if fw and bw or len(x)>4 else "; seen only on the way "+("in" if fw else "out"))+("" if op is None else f"; open ways: {', '.join(map(str,op)) or 'none of the six axes'}"))
    # what turns or slides on the bench
    A=[]; own=[]
    for q in sw:
        n=max(2,int(abs(q["q"][3])/2)+1) if q["q"][0]=="turn" else 2; C=np.array([L.box[q["I"]]@M[:,:3].T+M[:,3] for M in(along_path(q["q"],k/n) for k in range(n+1))]); pad=np.linalg.norm(C[1]-C[0],axis=-1).max(1)/2 if q["q"][0]=="turn" else np.zeros(len(q["I"])); lo,hi=C.min((0,2))-pad[:,None],C.max((0,2))+pad[:,None]; z=np.array(q["rest"],int)
        if not len(z): continue
        for k,i in enumerate(q["I"]):
            for v in z[((L.lo[z]<=hi[k])&(L.hi[z]>=lo[k])).all(1)]:
                if v in q["skip"]: continue                              # its own thread: judged as a screw on its way in
                if i in q["soft"] or v in q["soft"]: tied["move "+q["step"]]+=1; continue
                A.append((i,int(v),q["q"])); own.append(q)
    X=shared(job_path,A,[key("path",sig(a[0]),sig(a[1]),a[2],2) for a in A],j,lambda a:len(L.G[L.P[a[0]]["k"]][1])+len(L.G[L.P[a[1]]["k"]][1])); C={}
    for a,q,x in zip(A,own,X):
        few=min(MIN,.02*min(np.prod(L.hi[a[z]]-L.lo[a[z]]) for z in(0,1)))      # a small ball is not let off with 0.5 mm3
        if x is not None and x[0]>few: C.setdefault((q["step"],q["name"]),(q,[]))[1].append((x[0],x[1],a))
    for (st,nm),(q,c) in C.items():
        p=q["q"]; c.sort(key=lambda z:-z[0]); q["blocked"]=True; O.refuse(q["M"],st,"blocked",f"{nm} "+((f"screws {p[3]/360:g} turns of {p[4]:g} mm" if p[4] else f"swings {p[3]:g} degrees") if p[0]=="turn" else f"slides {list(p[1])} mm")+": "+"; ".join(f"{L.name(a[0])} strikes {L.name(a[1])}, {v:.2f} mm3 "+(f"at {g*p[3]:.2f} degrees" if p[0]=="turn" else f"after {g*np.linalg.norm(p[1]):.2f} mm") for v,g,a in c[:4])+(f"; and {len(c)-4} more" if len(c)>4 else ""))
    # held or resting: at the end of its step every new piece hangs together with what was there; when a tool leaves or a bench swings, all that stays still does
    nb=collections.defaultdict(list); [(nb[a].append(b),nb[b].append(a)) for (a,b),v in V.items() if v is None or v>=0]
    def reach(seen,groups):
        left=list(groups); seen=set(seen); edge=set(seen)
        while edge:
            near={k for i in edge for k in nb[i]}-seen; on=[b for b in left if near.intersection(b)]; edge={i for b in on for i in b}-seen; seen|=edge; left=[b for b in left if not near.intersection(b)]
        return left
    by=collections.defaultdict(list); [by[m["step"]].append(m) for m in mv if "remove" not in m["t"] and "move" not in m["t"]]
    def hand_holds(G,left):                                              # held {"until": step, "by": ""}: must hang together with the rest once that step is done
        h=G[0]["t"].get("held")
        if not h or not left: return left
        late=O.after.get(h.get("until")); st=O.steps.get(h.get("until"),{})
        if late is None or not str(h.get("by") or "").strip() or st.get("bench")!=G[0]["t"].get("bench") or list(O.after).index(h["until"])<=list(O.after).index(G[0]["step"]): O.refuse(G[0]["M"],G[0]["step"],"record","held needs until (a later step on the same bench) and by (what holds it)"); return left
        held.append((G[0]["step"],h["until"],h["by"])); who=lambda i:(L.P[i]["k"],L.P[i]["n"]); now=late[0][:late[1]]; mine={who(i) for b in left for i in b}; rest_=[i for i in now if who(i) not in mine]; off={who(i) for b in reach(rest_[:1],[[i] for i in rest_[1:]]+[[i] for i in now if who(i) in mine]) for i in b}; return [b for b in left if off.intersection(map(who,b))]
    held=[]; when={x:n for n,x in enumerate(O.after)}; hands=[]              # who holds what, from the end of which step to which
    for x,G in by.items():
        h=G[0]["t"].get("held")
        if isinstance(h,dict) and str(h.get("by") or "").strip() and h.get("until") in when and x in when and O.steps[h["until"]].get("bench")==G[0]["t"].get("bench") and when[h["until"]]>when[x]: hands.append((when[x],when[h["until"]],{(L.P[i]["k"],L.P[i]["n"]) for m in G for i in m["body"]},(x,h["until"],h["by"])))
    def still_held(x,left):
        """a swing or a tool taken out does not end a hold that the record says goes on"""
        out=[]
        for b in left:
            z=next((z for a,e,who,z in hands if a<=when.get(x,-1)<e and all((L.P[i]["k"],L.P[i]["n"]) in who for i in b)),None)
            if z is None: out.append(b)
            elif z not in held: held.append(z)
        return out
    say_loose=lambda M,x,left,t:O.refuse(M,x,"floats",f"{t} (gap over {TOUCH} mm): "+", ".join(f"{k} x{c}" for k,c in collections.Counter(L.kind(i) for b in left for i in b).items()))
    for x,G in by.items():
        new=[m["body"] for m in G]; left=reach(G[0]["H"][0][:G[0]["n0"]] or new[0],new if G[0]["n0"] else new[1:]); left=hand_holds(G,left); left and say_loose(G[0]["M"],x,left,"touches nothing that is there")
    for M,x,l,n,all_,J in O.loose:
        if (whole or M in mods) and n: left=[b for b in reach(l[:1],[[i] for i in l[1:n]]) if all_ or b[0] in J]; left=still_held(x,left); left and say_loose(M,x,left,"after this nothing holds")
    # tool and hand
    def grip(m,d):
        """what tool and hand must reach when m comes in along d; and whether it is a whole bench, which has no one screw head"""
        to=m["tool"]; on=[i for i in m["body"] if FASTENER.search(L.P[i]["k"][1])]; head=to and to.get("at","head")=="head"; crowd=False
        if head and not on and any(FASTENER.search(q["name"]) for q in by.get(m["step"],[])): to=head=None               # the washer beside the screw: the key is for the screw
        if head and len(m["body"])>1: crowd=True; to=head=None
        on=on if head and on else m["body"]; l=L.lo[m["body"]].min(0); h=L.hi[m["body"]].max(0); g=(to or {}).get("l",60)+2*PALM+10; H=[q for q in here(m) if (L.lo[q]<h+g).all() and (L.hi[q]>l-g).all()]
        return (m["body"],H,tuple(np.round(d,6)),to,on),crowd
    reach_key=lambda a:key("reach2",*[sig(q) for q in a[0]],"|",*[sig(q) for q in a[1]],a[2],json.dumps(a[3],sort_keys=True),*[sig(q) for q in a[4]],*a[5:])
    A=[]; own=[]; none=later=0
    for m in mv:
        H=here(m); to=m["tool"]
        if (m["way"] not in JUDGED and not m.get("flex")) or (not H and not to) or m["d"] is None or "remove" in m["t"]: continue
        if m.get("blocked"): later+=1; continue                          # no way in yet: tool and hand are asked when there is one
        a_,crowd=grip(m,m["d"]); none+=crowd; H,to,on=a_[1],a_[3],a_[4]
        A.append((m["body"],H,tuple(np.round(m["d"],6)),to,on)); own.append((m,""))
        if to and m["way"]=="turns" and "start" not in m and len(m["body"])<=2:      # the tool turns the screw all the way, from where its thread begins to bite: also there, and half way
            up=biting(m["body"],[q for q in H if any(O.fits.get(tuple(sorted((L.kind(q),L.kind(i)))),("",))[0]=="thread" for i in m["body"])],m["d"])
            for z,t_ in((1.,"where its thread begins"),(.5,"half way in")):
                if up>1.5: A.append((m["body"],H,tuple(np.round(m["d"],6)),to,on,round(up*z,2))); own.append((m,f", {up*z:.1f} mm out, {t_}"))
        if "start" in m:                                                 # over the whole stroke: where it starts, and as often between as the tool is long
            n=int(np.ceil(np.linalg.norm(m["d"])/to["l"])) if to else 1
            A.append((m["start"],H,tuple(np.round(m["d"],6)),to,m["start"])); own.append((m," at the start of its stroke"))
            if n>1: O.refuse(m["M"],m["step"],"tool",f"{m['name']}: the stroke is longer than the tool; split it into moves no longer than {to['l']:g} mm"); m["blocked"]=True
    X=shared(job_reach,A,[reach_key(a) for a in A],j,lambda a:len(a[1])); say(f"  {len(A)} tools and hands, {time.time()-t0:.0f} s",flush=True)
    for a,(m,at_),(T,H) in zip(A,own,X):
        w=lambda z:L.name((list(a[1])+[i for i in a[0] if i not in a[4]])[z]) if z>=0 else "?"
        if T: O.refuse(m["M"],m["step"],"tool",f"{m['tool'].get('name','tool')} at {m['name']}{at_}: {T[1]}; {w(T[0])} is in the way"); m["blocked"]=True
        if H: O.refuse(m["M"],m["step"],"hand",f"{m['name']}{at_}: {H[1]}; most often {w(H[0])} is in the way"); m["blocked"]=True
    spots=[]; R["made"]=dict(reached=[],said=collections.Counter(),bare=collections.OrderedDict()); star=[tuple(np.round(unit(np.array(v,float)),6)) for v in sorted(((a,b,c) for a in(-1,0,1) for b in(-1,0,1) for c in(-1,0,1) if a or b or c),key=lambda v:(sum(map(abs,v)),v))]
    for m in mv:                                                         # solder and what is poured comes into being where it is: no way in is asked, but does the tool that its step names reach it there, past what is there then?
        if m["way"] not in("soldered","poured") or m.get("blocked") or m.get("flex") or any(L.P[i]["k"] in L.soft or not(m["way"]=="poured" or MADE.search(L.mat[L.P[i]["k"]])) for i in m["body"]): continue
        to=m["tool"]
        if to: spots.append((m,[tuple(np.round(unit(m["d"]),6))] if m["d"] is not None else star[:1] if to.get("along") else star)); continue
        q=re.search(r"reflow|\boven\b|\bmaker|\bbought\b|\bmould",f"{m['t'].get('because')} {m['t'].get('hand')}",re.I)
        if q: R["made"]["said"][{"reflow":"in an oven","oven":"in an oven","mould":"in a mould"}.get(q[0].lower(),"by its maker")]+=1
        else: R["made"]["bare"].setdefault(m["step"],[]).append(m["name"])
    R["found"]=[]; axes=[tuple(map(float,d)) for d in ((0,0,1),(0,0,-1),(0,1,0),(0,-1,0),(1,0,0),(-1,0,0))]; tries=[]; dirs=lambda m,own_:[tuple(np.round(unit(m["d"]),6))] if own_ else []
    for m in mv:                                                         # (move, the pieces that must pass together, its ways, is a hand asked for)
        H=here(m)
        if not H or m.get("blocked") or m["way"] in JUDGED or m.get("flex") or m["t"].get("track") or "remove" in m["t"]: continue
        if m.get("carry"):                                               # stiff parts in a cable or a rubber boot: those that touch one another travel together
            left=set(m["carry"])
            while left:
                g={left.pop()}; e=set(g)
                while e: e={k for i in e for k in nb[i]}&left; g|=e; left-=e
                tries.append((m,tuple(sorted(g)),dirs(m,1) if m["d"] is not None else axes,False))
        elif not any(L.P[i]["k"] in L.soft or MADE.search(L.mat[L.P[i]["k"]]) for i in m["body"]) and m["way"]!="poured" and not m["bench"].startswith("leg ("): tries.append((m,tuple(m["body"]),dirs(m,m["d"] is not None)+axes,True))
    def lanes(H,I,d):
        """what each of the pieces I would pass on its way d, among H"""
        H=np.array(H); Rb=basis(-unit(np.array(d))); hb=L.box[H]@Rb.T; hl,hh=hb.min(1),hb.max(1); out=[]
        for i in I: b=L.box[i]@Rb.T; l,h=b.min(0),b.max(0); J=[int(q) for q in H[(hl[:,:2]<h[:2]).all(1)&(hh[:,:2]>l[:2]).all(1)&(hh[:,2]>l[2])]]; J and out.append((i,J,[fine(i,q) for q in J]))
        return out
    W=[(n,d,i,J,x) for n,(m,I,D,_) in enumerate(tries) for d in dict.fromkeys(D) for i,J,x in lanes(here(m),I,d)]; closed=set()
    for w,y in zip(W,shared(job_open,[(i,J,d,0.,x) for n,d,i,J,x in W],[key("open4",sig(i),*[sig(q) for q in J],d,x) for n,d,i,J,x in W],j,lambda a:len(a[1]))): y and closed.add(w[:2])
    A=[]; own=[]
    for n,d,i,J,x in W:
        if (n,d) not in closed: [(A.append((i,J[c:c+40],d,tw,x[c:c+40])),own.append((n,d))) for c in range(0,len(J),40) for tw in(0.,.541)]
    for a,o,(hit,th,core) in zip(A,own,shared(job_way,A,[key("way5",sig(a[0]),*[sig(q) for q in a[1]],a[2],a[3],a[4]) for a in A],j,lambda a:len(a[1])*len(L.G[L.P[a[0]]["k"]][1])**.5)):
        if hit or any(a[4][q]>=2 and (fit(a[0],a[1][q])[0]=="thread" or c>core_most(a[0],a[1][q],dia)) for q,c,dia in core): closed.add(o)
    free=collections.defaultdict(list); [free[n].append(d) for n,(m,I,D,_) in enumerate(tries) for d in dict.fromkeys(D) if (n,d) not in closed]
    A=[]; own=[]
    for n,(m,I,D,ask) in enumerate(tries):
        if not ask: free[n] or (O.refuse(m["M"],m["step"],"stiff",f"{m['name']}: '{m['way']}', but {', '.join(sorted({L.name(i) for i in I})[:4])}{' and more' if len(I)>4 else ''} in it is stiff and has no straight way in"+(f" along {[round(float(v),3) for v in D[0]]}" if m["d"] is not None else " along any of the six axes, and the step names none")),m.__setitem__("blocked",True)); continue
        for d in free[n]: A.append((*grip(m,d)[0],)); own.append((n,d))
    B_=[(m,d,(m["body"],grip(m,d)[0][1],d,dict({"at":"part"},**m["tool"]),m["body"])) for m,D in spots for d in D]; clear={}; wall={}
    for (m,d,a),(T,H) in zip(B_,shared(job_reach,[q[2] for q in B_],[reach_key(q[2]) for q in B_],j,lambda a:len(a[1]))):
        if not T and not H: clear.setdefault(id(m),d)
        else: wall.setdefault(id(m),(a,T or H))
    for m,_ in spots:
        if id(m) in clear: m["made"]=clear[id(m)]; R["made"]["reached"].append((m["step"],m["name"],m["tool"].get("name","tool"),list(clear[id(m)])))
        else: a,x=wall[id(m)]; O.refuse(m["M"],m["step"],"tool",f"{m['tool'].get('name','tool')} does not reach {m['name']} where it is made, from any side that was tried: {x[1]}; {L.name(a[1][x[0]]) if 0<=x[0]<len(a[1]) else '?'} is in the way"); m["blocked"]=True
    say(f"  {len(tries)} stiff moves by reason tried: {len(W)} looks, {len(A)} hands, {time.time()-t0:.0f} s",flush=True)
    for (n,d),(T,H) in zip(own,shared(job_reach,A,[reach_key(a) for a in A],j,lambda a:len(a[1]))):
        m=tries[n][0]
        if not T and not H and "found" not in m: m["found"]=d; R["found"].append((m["step"],m["M"],m["way"],m["name"],L.mat[L.P[m["body"][0]]["k"]],list(d)))
    fine_=lambda m:m["way"] in JUDGED or m.get("flex"); lone=lambda m:m["bench"].startswith("leg ("); track_={id(m) for m in why["track"]}
    def sort_of(m): return "refused" if m.get("blocked") or (m["way"] in JUDGED and m["d"] is None and m["H"][1]) else "first on its bench" if not m["H"][1] else "neighbours not tested" if lone(m) else "stiff, excused" if m.get("flex") or id(m) in track_ else "proven" if m["way"] in JUDGED else "way found by the program" if m.get("found") else "made there, tool reaches" if m.get("made") else "not judged"
    R["sections"]={}; [R["sections"].setdefault(m["M"],collections.Counter()).update([sort_of(m)]) for m in mv]; tot=sum(R["sections"].values(),collections.Counter())
    R.update(moves=len(mv),first=tot["first on its bench"],proven=tot["proven"],blocked=tot["refused"],swings=(len(sw),sum(bool(q.get("blocked")) for q in sw)),thin=thin,seconds=time.time()-t0,mods=mods,whole=whole,notool=none,later=later); refused=collections.Counter(q[0] for q in O.no)
    if sum(tot.values())!=len(mv) or any(m["way"] in JUDGED and m["H"][1] and not m.get("blocked") and m["d"] is not None and id(m) not in looked for m in mv): raise NoVerdict(f"{len(mv)} moves asked, {sum(tot.values())} counted, and not each of them was looked at")
    R["table"]={M:dict({c:R["sections"].get(M,{}).get(c,0) for c in CLASSES},pieces=sum(L.P[i]["k"][0]==M for i in range(L.N)),refusals=refused[M],record=M in O.J or M=="main") for M in mods+(["main"] if O.main else [])}
    row=lambda m:(m["step"],m["M"],m["way"],m["name"],L.mat[L.P[m["body"][0]]["k"]],str(m["t"].get("because") or "")); R["reason"]=[row(m) for k in("honest","carried") for m in why[k] if not m.get("found") and not m.get("made") and not m.get("blocked")]; R["carried"]=[row(m) for m in why["carried"] if not m.get("blocked")]; R["track"]=[row(m)[:5]+(str(m["t"]["track"]),) for m in why["track"]]
    def unjudged(m):
        """why no way was judged: a list for whoever has to give a way or a reason, no part of the verdict"""
        K_=[L.P[i]["k"] for i in m["body"]]; soft=[k in L.soft for k in K_]; return "soft" if all(soft) else "soft with stiff parts" if any(soft) else "comes into being where it is" if m["way"]=="poured" or any(MADE.search(L.mat[k]) for k in K_) else "stiff"
    R["unjudged"]=[(unjudged(m),"/".join(L.P[m["body"][0]]["k"]),*row(m)) for k in("honest","carried") for m in why[k] if not m.get("found") and not m.get("made") and not m.get("blocked")]; R["flex"]=[(m["step"],m["name"],m["flex"],m.get("bite",0.)) for m in why["flex"] if not m.get("blocked")]; R["stiff"]=sum(q[2]=="stiff" for q in O.no if q[0] in mods or whole)
    R["tails"]=[(mv[n]["step"],c,str(mv[n]["t"]["tails"].get("because") or "")) if isinstance(n,int) else (n,c,"pairs with something soft tied back") for n,c in tied.items()]
    R["stays"]=O.stays; R["held"]=held; R["allowed"]=[(*k,*v) for k,v in sorted(allowed.items())]; lonely=[m for m in mv if m["bench"].startswith("leg (")]; R["lonely"]=list(dict.fromkeys(m["step"] for m in lonely)),len(lonely); R["alone"]=sum(sort_of(m)=="neighbours not tested" and m["way"] in JUDGED for m in lonely)
    R["no"]=[r for r in O.no if r[0] in mods or r[0] in("main","tool") and whole]; return R
# ------------------------------------------------------------------ the finished leg bends
def turn(p,a):
    """about the line through (x,z)=p along y, x towards z, degrees"""
    return about([p[0],0,p[1]],[0,-1,0],a)
MOTIONS={}; ENDS=[]; OPEN=[]
def ends(joint):
    """degrees the leg bends in the check: v2/layout.py says it"""
    return (0.,float(LAY.KNEE["flex_max"])) if joint=="knee" else (-float(LAY.ANKLE["pf"]),float(LAY.ANKLE["df"]))
def parts_of(joint,step): lo,hi=ends(joint); return np.linspace(lo,hi,int(np.ceil((hi-lo)/step))+1)
def shares(M,q):
    """the ankle's form: {"motion": {"axis","angle":[..],"slide":[mm..],"share":{kind:[of each piece]},"side":{"axis","mm":[..],"share":{kind:x}},"tilt":{"pivot":[x,y,z],"axis":[x,y,z],"deg":[..],"share":{kind:x}} (a turn, right-handed about axis through pivot, before the slide),"pushed_by":{kind:"module/kind"},"closed_discs":file}}, by ankle angle. A kind whose pieces take different shares is squeezed"""
    D={}; sq={k:v for k,v in q["share"].items() if len(set(v))>1}; full=max((y for x,y in zip(q["angle"],q["slide"]) if ends("ankle")[0]<=x<=ends("ankle")[1]),key=abs); sd=q.get("side") or {}; by=q.get("pushed_by") or {}
    for k,v in q["share"].items():
        if k in sq: continue
        D[k]=dict(joint="ankle",kinds=[k],axis=q["axis"],table=[[x,y*v[0]] for x,y in zip(q["angle"],q["slide"])],pushed_by=by.get(k),why="as its owner's table says")
        if k in sd.get("share",{}): D[k]["side"]=dict(axis=sd["axis"],table=[[x,y*sd["share"][k]] for x,y in zip(q["angle"],sd["mm"])])
        tl=q.get("tilt") or {}
        if k in tl.get("share",{}): D[k]["tilt"]=dict(pivot=tl["pivot"],axis=tl["axis"],table=[[x,y*tl["share"][k]] for x,y in zip(q["angle"],tl["deg"])])
    assert D or not sq,"every kind is squeezed: nothing carries them"
    if sq: next(iter(D.values())).update(squeezed={k:[full*z for z in v] for k,v in sq.items()},closed=q.get("closed_discs"))
    return D
def slid(m,x):
    """mm, as a vector, of a declared slide at angle x"""
    v=unit(m["axis"])*np.interp(x,*np.array(m["table"],float).T); d=m.get("side"); return v+unit(d["axis"])*np.interp(x,*np.array(d["table"],float).T) if d else v
def shut(m,k,n):
    """the owner's closed shape of piece n of a squeezed kind, in leg coordinates; None if there is none"""
    return drawn(m["closed"],k[1]+"_closed",n) if m.get("closed") else None
def drawn(file,key,n):
    """solid n of a kind in another shape than its own, from a file its owner made: key:v [piece, corner, xyz] in leg coordinates, key:f the triangles"""
    z=np.load(file if os.path.isabs(file) else ROOT+"/"+file); q=m3.Manifold(m3.Mesh(z[key+":v"][n].astype("f4"),z[key+":f"].astype("u4")))
    if q.is_empty() or q.volume()<=0: raise ValueError(f"shape {key}[{n}] is not a closed solid")
    return q
def motions(out,folder,say):
    """what moves with a joint but not with a group of the layout. {"motions": {name: ..}} in v2/out/<module>.json or order/<module>.json:
    slides: {"joint":"ankle","kinds":["spring_shoe",..],"axis":[x,y,z],"table":[[deg,mm],..],"pushed_by":"ankle/spring_pin","squeezed":{"disc_up":[mm of each piece at the end of the table]},"why":""}
    bends:  {"joint":"ankle","kinds":["heat_strap"],"bends":true,"shapes":{"file":"..npz","at":{"20":"key",..}},"why":""}      taken out of the test, and said so; the shapes its owner drew are judged at their angles. -> pieces that bend, lines to print, refusals"""
    MOTIONS.clear(); bend=set(); squeezed={}; lines=[]; no=[]; ENDS.clear(); OPEN.clear()
    for M in sorted({k[0] for k in L.kinds}):
        D={}
        for f in(f"{folder}/{M}.json",f"{out}/{M}.json"):
            try:
                D.update(json.load(open(f)).get("motions") or {}); q=json.load(open(f)).get("motion")
                if q: D.update(shares(M,q))
            except FileNotFoundError: pass
            except Exception as e: no.append(f"motions of {M} are not readable: {type(e).__name__} {e}")
        for n,m in D.items():
            try:
                K_=[(M,k) for k in m["kinds"]]; assert K_ and all(k in L.at for k in K_),"kinds that are not there"; assert m["joint"] in("knee","ankle"),"joint must be knee or ankle"; assert str(m.get("why") or "").strip(),"no why"; I=[i for k in K_ for i in L.at[k]]
                if m.get("bends"):
                    bend|=set(I); sh=m.get("shapes") or {}; at=sorted((float(x),key) for x,key in (sh.get("at") or {}).items()); lo,hi=ends(m["joint"]); assert not sh or (at and len(K_)==1 and all(lo-1e-9<=x<=hi+1e-9 for x,_ in at)),f"shapes: one kind, and angles from {lo} to {hi}"
                    new=[(i,m["joint"],x,drawn(sh["file"],key,n)) for x,key in at for n,i in enumerate(I)]; ENDS.extend(new)
                    if at: lines.append(f"BENDS, JUDGED ONLY AT {', '.join(f'{x:g}' for x,_ in at)} DEGREES of the {m['joint']}, in the shapes its owner drew, and not between: '{n}' ({m['kinds'][0]}), {len(I)} pieces: {m['why']}"); continue
                    lines.append(f"BENDS, NOT JUDGED HERE: '{n}' ({', '.join(m['kinds'])}), {len(I)} pieces, as {M} declares: {m['why']}"); continue
                T=np.array(m["table"],float); lo,hi=ends(m["joint"]); base={L.group[k] for k in K_}; Q={(M,k):v for k,v in(m.get("squeezed") or {}).items()}
                assert T.ndim==2 and len(T)>1 and T.shape[1]==2 and (np.diff(T[:,0])>0).all() and T[0,0]<=lo and T[-1,0]>=hi,f"table must run from {lo} to {hi} degrees"; assert abs(np.interp(0,*T.T))<1e-6,"it must stand in its drawn place at 0 degrees"; assert len(base)==1,"its kinds stand in different groups"; assert len(m["axis"])==3 and any(m["axis"]),"axis"
                assert np.linalg.norm(slid(m,0))<1e-6 and (not m.get("tilt") or abs(np.interp(0,*np.array(m["tilt"]["table"],float).T))<1e-6),"it must stand in its drawn place at 0 degrees"; by=tuple(m["pushed_by"].split("/",1)) if m.get("pushed_by") else None; assert not by or by in L.at,"pushed_by names no kind"; assert all(k in L.at and len(v)==len(L.at[k]) for k,v in Q.items()),"squeezed needs one mm for each piece"; assert n not in LAYOUT_GROUPS and n not in MOTIONS,"name already used"
                if not by: OPEN.append(f"{M}: nothing is named that pushes {', '.join(m['kinds'])} along its declared motion")
                MOTIONS[n]=dict(m,base=base.pop(),by=by); [L.group.__setitem__(k,n) for k in K_]; bend|={i for k in Q for i in L.at[k]}; squeezed[n]=[(i,float(z)) for k,v in Q.items() for i,z in zip(L.at[k],v)]
                lines.append(f"DECLARED MOTION, taken from {M}: '{n}' ({', '.join(m['kinds'])}), {len(I)} pieces, slides {T[:,1].min():g} to {T[:,1].max():g} mm along {np.round(unit(m['axis']),3).tolist()}"+(f", tilts up to {max(abs(q[1]) for q in m['tilt']['table']):.2f} degrees" if m.get("tilt") else "")+f" with the {m['joint']}, "+(f"pushed by {m['pushed_by']}" if by else "NOT TESTED whether anything pushes it (no pushed_by)")+f": {m['why']}"+(f". {len(squeezed[n])} squeezed pieces are judged only at rest and at the end of the travel, "+("there in the closed shape their owner drew" if m.get("closed") else "with their shape at rest, not against each other") if Q else ""))
            except (AssertionError,KeyError,TypeError,ValueError,AttributeError,IndexError,OSError) as e: no.append(f"motion '{n}' of {M} is not readable: {type(e).__name__} {e}")
    f=os.path.dirname(os.path.abspath(out))+"/leaves.json"                # the knee shroud: {"turns_from_deg": {"covers/knee_leaf_1": 28.8, ..}}: still with the shank until then, from there with the thigh
    if os.path.exists(f):
        try:
            D=collections.defaultdict(list); q=json.load(open(f)); by_={tuple(k.split("/",1)):tuple(v.split("/",1)) for k,v in (q.get("taken_by") or {}).items()}; [D[float(x)].append(tuple(k.split("/",1))) for k,x in q["turns_from_deg"].items()]
            for x,K_ in sorted(D.items()):
                n=f"turns from knee {x:g}"; gone=[k for k in K_ if k not in L.at]; K_=[k for k in K_ if k in L.at]
                if gone: no.append(f"motion '{n}': no such kinds: {', '.join('/'.join(k) for k in gone)}")
                if not K_: continue
                if {L.group[k] for k in K_}!={"shank"} or not 0<=x<=ends("knee")[1]: no.append(f"motion '{n}': its kinds must stand in group shank and it must start between 0 and {ends('knee')[1]:g}"); continue
                MOTIONS[n]=dict(joint="knee",kinds=[k[1] for k in K_],base="shank",after=x,by=None,taken=[["/".join(k),"/".join(by_[k])] for k in K_ if by_.get(k) in L.at]); alone=[k for k in K_ if by_.get(k) not in L.at]; [L.group.__setitem__(k,n) for k in K_]
                lines.append(f"DECLARED MOTION, taken from v2/leaves.json: {', '.join('/'.join(k) for k in K_)} stand still until the knee is bent {x:g} degrees, then turn with the thigh"); alone and OPEN.append(f"{K_[0][0]}: nothing is named that takes {', '.join(k[1] for k in alone)} along with the thigh from knee {x:g} on (taken_by in v2/leaves.json)")
        except Exception as e: no.append(f"v2/leaves.json is not readable: {type(e).__name__} {e}")
    return bend,squeezed,lines,no
LAYOUT_GROUPS=("thigh","shank","foot","kbody","krod","abody","arod")
def pose(lay,knee,ankle):
    out=dict(shank=np.eye(3,4))
    for g,axis,tr,eye,a in(("k",lay.KNEE["axis"],lay.K_TRUN,lay.K_EYE,knee),("a",lay.ANKLE["axis"],lay.A_TRUN,lay.A_EYE,ankle)):
        T=turn(axis,a); e=T[:,:3]@[eye[0],0,eye[1]]+T[:,3]; v0=np.subtract(eye,tr); v=np.array([e[0],e[2]])-tr; b=np.degrees(np.arctan2(v[1],v[0])-np.arctan2(v0[1],v0[0])); b=(b+180)%360-180; B=turn(tr,b); u=v/np.linalg.norm(v); s=np.linalg.norm(v)-np.linalg.norm(v0)
        out["thigh" if g=="k" else "foot"]=T; out[g+"body"]=B; out[g+"rod"]=np.c_[B[:,:3],B[:,3]+s*np.array([u[0],0,u[1]])]
    for n,m in MOTIONS.items():                                          # a declared slide along a line, beside the group it stands on; or a turn about a joint that starts late
        if "after" in m: out[n]=mul(out[m["base"]],turn((lay.KNEE if m["joint"]=="knee" else lay.ANKLE)["axis"],max(0.,(knee if m["joint"]=="knee" else ankle)-m["after"]))); continue
        M=np.eye(3,4); x=knee if m["joint"]=="knee" else ankle; M[:,3]=slid(m,x); z=m.get("tilt"); M=mul(M,about(z["pivot"],z["axis"],float(np.interp(x,*np.array(z["table"],float).T)))) if z else M; out[n]=mul(out[m["base"]],M)
    return out
GRID,CELL=1.5,1.2; NEAR=2*(GRID/3**.5+CELL*3**.5/2)                         # mm. Points on every skin: no spot of a skin is farther than NEAR/2 = 1.9 mm from one of its own points
def dots(k):
    """points all over the skin of kind k, in its own coordinates: triangles cut finer than GRID, then one point for each cube of CELL"""
    V,F=L.G[k]; T=V[F]; n=np.maximum(1,np.ceil(np.linalg.norm(T-np.roll(T,1,1),axis=2).max(1)/GRID)).astype(int); out=[V]
    for c in np.unique(n[n>1]):
        a,b=np.array([(x,y) for x in range(c+1) for y in range(c+1-x)]).T/c; Q=T[n==c]; out.append((Q[:,None,0]*(1-a-b)[None,:,None]+Q[:,None,1]*a[None,:,None]+Q[:,None,2]*b[None,:,None]).reshape(-1,3))
    c=np.floor(np.concatenate(out)/CELL).astype(np.int64)+2000; u=np.unique(c[:,0]*4000*4000+c[:,1]*4000+c[:,2]); return (np.stack([u//16000000,u//4000%4000,u%4000],1)-2000+.5)*CELL
def rel(which,x,o,a,b): q=pose(LAY,x,o) if which=="knee" else pose(LAY,o,x); return mul(inv(q[b]),q[a])
REACH=8.                                                                  # mm: how far the coarse look measures
def cloud(i): return keep(_D,i,lambda:keep(DOTS,L.P[i]["k"],lambda:dots(L.P[i]["k"]),1e9)@L.P[i]["T"][:,:3].T+L.P[i]["T"][:,3],400)
HOP=.2; CLOSE=.02; RUB=.1                                                             # mm: between two poses that are tried no corner of the piece moves farther than this from the nearer one; mm3: the smallest growth of an overlap that is said
JOINTS=dict(thigh="k",kbody="k",krod="k",foot="a",abody="a",arod="a",shank="")
def joints(g): return JOINTS[g] if g in JOINTS else "".join(sorted(set(joints(MOTIONS[g]["base"])+MOTIONS[g]["joint"][0])))
def between(a,b): q="".join(sorted(set(joints(a)+joints(b)))); return {"k":"knee","a":"ankle","ak":"both","":""}[q]
def relp(k,a,ga,gb):
    q=keep(_Q,("pose",k,a),lambda:pose(LAY,k,a),300); return mul(inv(q[gb]),q[ga])
def roots(which):
    K,A_=([(float(a),float(b)) for a,b in zip(X[:-1],X[1:])] if which in(q,"both") else [(0.,0.)] for q in("knee","ankle") for X in[parts_of(q,8.)]); return [(*k,*a) for k in K for a in A_]
def swing(c,ga,gb,C):
    """a cell of angles (knee from, to, ankle from, to). -> the pose in its middle, the corners there, how far a corner can be from there anywhere in the cell (the ends of the cell, and the bow of the path between them), and which joint does more of it"""
    k0,k1,a0,a1=c; k,a=(k0+k1)/2,(a0+a1)/2; M=relp(k,a,ga,gb); P=C@M[:,:3].T+M[:,3]; far=lambda k,a:np.linalg.norm(C@(q:=relp(k,a,ga,gb))[:,:3].T+q[:,3]-P,axis=1).max()
    dk=max(far(k0,a),far(k1,a)) if k1>k0 else 0.; da=max(far(k,a0),far(k,a1)) if a1>a0 else 0.; return M,P,1.05*(dk+da)+.035*((k1-k0)**2+(a1-a0)**2),a1==a0 or (k1>k0 and (dk>da or (dk==da and k1-k0>=a1-a0)))
def halves(c,knee): k0,k1,a0,a1=c; k,a=(k0+k1)/2,(a0+a1)/2; return [(k0,k,a0,a1),(k,k1,a0,a1)] if knee else [(k0,k1,a0,a),(k0,k1,a,a1)]
def rub(i,q):
    """mm3 of overlap that is a strike between these two: RUB, but for a thin wire or a small pin a fiftieth of the smaller piece, for a 0.2 mm wire goes right through a 0.6 mm pin with 0.07 mm3"""
    return min([RUB]+[max(.005,.02*abs(m.volume())) for m in(own_solid(L.P[z]["k"]) for z in(i,q)) if m is not None])
def job_near(a):
    """the coarse look at one pair: the cells of angles in which they could touch. A cell is let go when the gap in its middle, measured between points on the skins, is wider than anything moves within the cell"""
    from scipy.spatial import cKDTree
    i,j,which=a; ga,gb=L.group[L.P[i]["k"]],L.group[L.P[j]["k"]]; out=[]; S=roots(which); swap=q=tree=None
    while S:
        c=S.pop(); M,P,d,wide=swing(c,ga,gb,L.box[i])
        if apart(P,j)>d: continue
        if d<20:
            if tree is None: swap=len(cloud(i))>len(cloud(j)); q=cloud(j) if swap else cloud(i); t=i if swap else j; tree=keep(_T,t,lambda:cKDTree(cloud(t)),120); lo,hi=cloud(t).min(0),cloud(t).max(0)
            m=inv(M) if swap else M; up=d+NEAR+.01; Q=q@m[:,:3].T+m[:,3]; Q=Q[((Q>lo-up)&(Q<hi+up)).all(1)]
            if not len(Q) or tree.query(Q,distance_upper_bound=up)[0].min()-NEAR>=d: continue
        if d<=1.5: out.append(c)
        else: S+=halves(c,wide)
    return sorted(out)
def span(which): lo,hi=ends(which); return sorted({*range(int(np.ceil(lo)),int(hi)+1),*(int(x) if x==int(x) else x for x in(lo,hi))})
def job_bend(a):
    """piece i against piece j, as solids, in the cells the coarse look left. A cell is let go when the gap of the solids in its middle is wider than the movement in it; else it is halved, until nothing in it moves farther than hop.
    -> (worst growth of overlap over that in the neutral pose, at which knee and ankle, whether they stay so close that only single poses were tried)"""
    i,j,which,cells=a[:4]; hop=a[4] if len(a)>4 else HOP; m,n=solid(i),solid(j)
    if m is None or n is None: return None
    ga,gb=L.group[L.P[i]["k"]],L.group[L.P[j]["k"]]; C=L.box[i]; scr=[(g,t) for g,t in((ga,i),(gb,j)) if L.P[t]["k"] in(("kdrive","screw"),("adrive","screw"))]; base=0. if apart(C,j)>0 else (m^n).volume(); worst=(0.,0.,0.); close=False; lead=4.; ways=3; bars={}
    ends=lambda c:[relp(k,a,ga,gb) for k in {c[0],(c[0]+c[1])/2,c[1]} for a in {c[2],(c[2]+c[3])/2,c[3]}]; Cj=corners(j); A=[M for c in cells for M in ends(c)]
    if not scr: n=trimmed(n,C,A); m=trimmed(m,Cj,[inv(M) for M in A])    # a piece far larger than what comes near it is cut down first; exact, since overlaps are measured, and gaps only up to the 1 mm of margin
    for c0 in cells:
        S=[c0]; near,part=n,m
        if not scr and n.num_tri()+m.num_tri()>5000: A=ends(c0); near=trimmed(n,C,A); part=trimmed(m,Cj,[inv(M) for M in A])
        while S:
            c=S.pop(); M,P,d,wide=swing(c,ga,gb,C)
            if apart(P,j)>d: continue
            k,a=(c[0]+c[1])/2,(c[2]+c[3])/2
            if not scr: q=part.transform(M); v=(q^near).volume(); beside=near
            else:                                                        # a ball screw always turns while its nut slides, also where a still one would happen to be clear: both hands are tried
                g0,t=scr[0]; z_=pose(LAY,k,a); p,u=(LAY.K_TRUN,LAY.K_DIR) if g0[0]=="k" else (LAY.A_TRUN,LAY.A_DIR); s=float(mul(inv(z_[g0]),z_[g0[0]+"rod"])[:,3]@np.array([u[0],0,u[1]])); z=lambda b:about([p[0],0,p[1]],[u[0],0,u[1]],b)
                N=inv(M) if t==i else M; X=(Cj if t==i else C)@N[:,:3].T@np.array([u[0],0,u[1]])+N[:,3]@np.array([u[0],0,u[1]]); lo,hi=int(np.floor((X.min()-1.5)/4)),int(np.ceil((X.max()+1.5)/4))      # only the length of screw beside the other piece, with 1.5 mm to spare; a turn about its own axis leaves every slice where it is, so this is exact
                if (lo,hi) not in bars: bars[lo,hi]=(m if t==i else n).trim_by_plane((u[0],0.,u[1]),4.*lo).trim_by_plane((-u[0],0.,-u[1]),-4.*hi); bars[lo,hi].num_tri()      # worked out once, here
                T_=[((bars[lo,hi].transform(z(b)) if t==i else m).transform(M),bars[lo,hi].transform(z(b)) if t==j else n) for b in(360*s/lead,-360*s/lead)]; V_=[(x^y).volume() for x,y in T_]; ways&=sum(1<<e for e in(0,1) if V_[e]-base<=RUB); v=min(V_); q,beside=T_[V_.index(v)]      # which hands of thread clear is remembered, and one of them must clear all that ride on the screw
            worst=max(worst,(v-base,k,a))
            if v-base>MIN: continue                                      # they strike here: no need to look closer
            if v<=1e-4 and d<1 and q.min_gap(beside,1.01*d)>=d: continue     # clear in the whole cell, not only in its middle
            if d<=hop: close=True
            else: S+=halves(c,wide)
    return round(worst[0],3),worst[1],worst[2],close,ways
WINDOW=dict(degrees=2.,mm=1.); STOPSTEP=.05                               # a stop: between the last clear pose and the one by which it must have met there may lie no more than this; mm: no corner is farther than this from a tried pose
def meeting(q,i,j):
    """x -> the pose of piece i against piece j, x degrees of the joint, or mm along, or degrees of its own turn, from the drawn place"""
    if "joint" in q: ga,gb=L.group[L.P[i]["k"]],L.group[L.P[j]["k"]]; return lambda x:relp(x if q["joint"]=="knee" else 0.,x if q["joint"]=="ankle" else 0.,ga,gb)
    if "along" in q: u=unit(np.array(q["along"],float)); return lambda x:np.c_[np.eye(3),u*x]
    return lambda x:about(q["turn"]["at"],q["turn"]["axis"],x)
def job_touch(a):
    """piece i on its way to its stop j, by row q: from x0 to where the window opens every pose must be clear, at its end they must have met.
    -> (worst growth of overlap before the window, at which x; growth at the window's end; the x where it passes RUB), or None: a mesh is not closed"""
    i,j,q,x0=a; q=json.loads(q); m,n=solid(i),solid(j)
    if m is None or n is None: return None
    M=meeting(q,i,j); C=L.box[i]; at=lambda x:C@M(x)[:,:3].T+M(x)[:,3]; base=max(0.,(m^n).volume()); grown=lambda x:(m.transform(M(x))^n).volume()-base
    first,by=float(q["from"]),float(q["by"]); worst=max((grown(x),x) for x in(x0,first)); S=[(min(x0,first),max(x0,first))]
    while S:
        lo,hi=S.pop(); x=(lo+hi)/2; P=at(x); d=max(np.linalg.norm(at(y)-P,axis=1).max() for y in(lo,hi))
        if apart(P,j)>d: continue
        t=m.transform(M(x)); v=(t^n).volume()-base; worst=max(worst,(v,x))
        if v>RUB: continue
        if v<=1e-4 and base<=1e-4 and d<1 and t.min_gap(n,1.01*d+1e-6)>=d: continue
        if d>STOPSTEP: S+=[(lo,x),(x,hi)]
    end=grown(by); lo,hi=first,by
    if end>RUB:
        for _ in range(14): x=(lo+hi)/2; lo,hi=(lo,x) if grown(x)>RUB else (x,hi)
    return round(worst[0],3),round(worst[1],3),round(end,3),round(hi,3)
def touches(folder,mods=None):
    """"touches" in order/<module>.json: [{"a":"m/kind","b":"m/kind" (or a list of them; "m/kind[2]" is one piece),"from":112.0,"by":113.0,"why":"..", and one of "joint":"knee" or "ankle"; "along":[x,y,z] (a slides, in mm); "turn":{"at":[x,y,z],"axis":[x,y,z]} (a turns, in degrees)}]
    -> rows that can be read: (module, number, row, pieces a, pieces b, where the clear way starts), refusals"""
    out=[]; no=[]; num=lambda v:isinstance(v,(int,float)) and not isinstance(v,bool); vec=lambda v:isinstance(v,list) and len(v)==3 and all(map(num,v)); some=lambda v:vec(v) and any(v)
    for M in sorted({k[0] for k in L.kinds}):
        if mods and M not in mods: continue
        try: rows=json.load(open(f"{folder}/{M}.json")).get("touches") or []
        except (OSError,ValueError): continue                            # said elsewhere
        if not isinstance(rows,list): no.append(f"{M} touches: is no list"); continue
        for n,q in enumerate(rows):
            q=q if isinstance(q,dict) else {}; bad=[]; I=[]; way=[w for w in("joint","along","turn") if w in q]
            for w in "ab":
                P=[]; names=q.get(w); names=names if isinstance(names,list) else [names]
                for t in names:
                    z=re.fullmatch(r"([^/\[]+)/([^\[]+)(?:\[(\d+)\])?",str(t or "")); at=L.at.get((z[1],z[2]),[]) if z else []
                    if z and z[3] is not None: at=at[int(z[3]):int(z[3])+1]
                    if not len(at): bad.append(f"{w}: no such piece {t}")
                    P+=[i for i in at if i<L.N]
                I.append(sorted(set(P)))
            if set(I[0])&set(I[1]): bad.append("a and b name the same piece")
            if len(way)!=1: bad.append("one of joint, along, turn")
            elif way[0]=="joint" and q["joint"] not in("knee","ankle"): bad.append("joint: knee or ankle")
            elif way[0]=="along" and not some(q["along"]): bad.append("along: [x,y,z]")
            elif way[0]=="turn" and not(isinstance(q["turn"],dict) and vec(q["turn"].get("at")) and some(q["turn"].get("axis"))): bad.append('turn: {"at":[x,y,z],"axis":[x,y,z]}')
            if not str(q.get("why") or "").strip(): bad.append("why")
            a,b=q.get("from"),q.get("by"); unit_="mm" if way==["along"] else "degrees"
            if not num(a) or not num(b) or abs(b)<=abs(a) or a*b<0: bad.append("from and by: numbers, by farther out than from")
            elif abs(b-a)>WINDOW[unit_]+1e-9: bad.append(f"from {a:g} to {b:g} is a window of {abs(b-a):g} {unit_}; {WINDOW[unit_]:g} at most, or it would hide a strike")
            x0=0.
            if not bad and way==["joint"]:
                lo,hi=ends(q["joint"]); off_=sorted({f"{L.kind(i)} and {L.kind(j)}" for i in I[0] for j in I[1] if between(L.group[L.P[i]["k"]],L.group[L.P[j]["k"]])!=q["joint"]}); up=b>0
                if off_: bad.append(f"the {q['joint']} alone does not move {off_[0]} against each other")
                if (b<hi) if up else (b>lo): bad.append(f"by {b:g}, but the {q['joint']} is bent on to {hi if up else lo:g}: a stop it goes past is none")
                x0=lo if up else hi
            if bad: no.append(f"{M} touches[{n}] {q.get('a')} | {q.get('b')}: "+"; ".join(bad)); continue
            out.append((M,n,q,*I,x0))
    # a pair with a stop at either end of the joint: each one's clear way begins where the other's window opens
    for t,(M,n,q,A,B,x0) in enumerate(out):
        if "joint" in q:
            o=[float(z["from"]) for _,_,z,C,D,_ in out if z.get("joint")==q["joint"] and z["by"]*q["by"]<0 and (set(A)&set(C) and set(B)&set(D) or set(A)&set(D) and set(B)&set(C))]
            if o: out[t]=(M,n,q,A,B,min([x0,*o],key=abs))
    return out,no
def stops(rows,j,lay):
    """judges the rows of touches(). -> lines, refusals"""
    A=[(i,k,json.dumps(q,sort_keys=True),x0) for _,_,q,I,J,x0 in rows for i in I for k in J]; X=iter(shared(job_touch,A,[key("touch1",L.P[a[0]]["sig"],L.P[a[1]]["sig"],L.group[L.P[a[0]]["k"]],L.group[L.P[a[1]]["k"]],a[2:],lay) for a in A],j)); lines=[]; no=[]
    for M,n,q,I,J,x0 in rows:
        nm=lambda v:", ".join(v) if isinstance(v,list) else v; head=f"{M} touches[{n}] {nm(q['a'])} | {nm(q['b'])}"; u="mm" if "along" in q else f"degrees of the {q['joint']}" if "joint" in q else "degrees"; Y={i:[next(X) for _ in J] for i in I}; bad=[]; met=[]
        for i,y in Y.items():
            if any(v is None for v in y): bad.append(f"{L.name(i)}: a mesh is not closed, not judged"); continue
            k=max(range(len(y)),key=lambda k:y[k][0])
            if y[k][0]>RUB: bad.append(f"{L.name(i)} strikes {L.name(J[k])} too early, {y[k][0]:.2f} mm3 at {y[k][1]:g} {u}; it must be clear up to {q['from']:g}")
            if max(v[2] for v in y)<=RUB: bad.append(f"{L.name(i)} has not met it by {q['by']:g} {u}: nothing stops it there")
            else: met.append(min(v[3] for v in y if v[2]>RUB))
        if bad: no.append(f"{head}: "+"; ".join(bad[:6])+(f"; and {len(bad)-6} more" if len(bad)>6 else "")); continue
        limp=sorted({L.kind(i) for i in I+J if L.P[i]["k"] in L.soft}); lines.append(f"STOP PROVEN: {head}, {len(I)} | {len(J)} pieces: clear from {x0:g} to {q['from']:g} {u}, met at {min(met):.2f}"+(f" to {max(met):.2f}" if max(met)-min(met)>.005 else "")+f", which is before {q['by']:g}: {q['why']}"+(f" ({', '.join(limp)}: soft, taken in the shape it is drawn in)" if limp else ""))
    return lines,no
AGAIN=3.                                                                   # mm3: bites up to this may come from the flats of the meshes; they are judged again with finer ones, and that verdict counts
@njit(cache=True)
def _off(P,A,B,C,lo,hi,t):
    n=0
    for x in range(len(P)):
        p=P[x]; near=False
        for y in range(len(A)):
            if p[0]<lo[y,0]-t or p[0]>hi[y,0]+t or p[1]<lo[y,1]-t or p[1]>hi[y,1]+t or p[2]<lo[y,2]-t or p[2]>hi[y,2]+t: continue
            a=A[y]; u=B[y]-a; v=C[y]-a; w=p-a; uu=(u*u).sum(); vv=(v*v).sum(); uv=(u*v).sum(); wu=(w*u).sum(); wv=(w*v).sum(); D=uu*vv-uv*uv; d=1e18
            if D>1e-14:
                s=(vv*wu-uv*wv)/D; q=(uu*wv-uv*wu)/D
                if s>=0 and q>=0 and s+q<=1: d=((w-s*u-q*v)**2).sum()
            if d>t*t:
                for g,h in((a,u),(a,v),(B[y],C[y]-B[y])):
                    l=(h*h).sum(); s=min(1.,max(0.,((p-g)*h).sum()/l)) if l>0 else 0.; d=min(d,((p-g-s*h)**2).sum())
            if d<=t*t: near=True; break
        n+=not near
    return n
def off(P,V,F,t):
    """how many of the points P lie farther than t from the skin V,F"""
    A,B,C=(V[F[:,i]].astype(float) for i in range(3)); return int(_off(np.unique(P.astype(float),axis=0),A,B,C,np.minimum(np.minimum(A,B),C),np.maximum(np.maximum(A,B),C),float(t)))
def redraw(K_,meshes,scripts=None):
    """puts finer meshes of the kinds K_ into the leg, if they are the same shapes. -> the kinds that got one, and why others did not"""
    import tempfile,shutil,importlib.util
    sp=importlib.util.spec_from_file_location("finer",HERE+"/finer.py"); F_=importlib.util.module_from_spec(sp); sp.loader.exec_module(F_); d=tempfile.mkdtemp(prefix="fine-"); new=set(); why=[]
    try:
        fit_=lambda k,Z:all(k[1]+q in Z for q in(":v",":f",":e",":cv",":cf")) and Z[k[1]+":cv"].shape==L.G[k][0].shape and Z[k[1]+":cf"].shape==L.G[k][1].shape and (Z[k[1]+":cf"]==L.G[k][1]).all() and abs(Z[k[1]+":cv"]-L.G[k][0]).max()<=.002      # drawn finer beside the very mesh that is judged here, or it is not used
        for M in sorted({k[0] for k in K_}):                              # what the owner has stored beside the meshes is not drawn again
            f=f"{meshes}/finer/{M}.npz"; Z=dict(np.load(f)) if os.path.exists(f) else {}; mine={k for k in K_ if k[0]==M}; have={k for k in mine if fit_(k,Z)}
            if have==mine: shutil.copyfile(f,f"{d}/{M}.npz")
        rest=[k for k in sorted(K_) if not os.path.exists(f"{d}/{k[0]}.npz")]; print(f"  finer meshes: {len(K_)-len(rest)} kinds stored beside the others, {len(rest)} to be drawn now",flush=True)
        if rest: F_.make(d,meshes,["/".join(k) for k in rest],scripts=scripts)
        for k in sorted(K_):
            f=f"{d}/{k[0]}.npz"; n="/".join(k)
            if not os.path.exists(f): t=open(f"{d}/{k[0]}.txt").read().strip().split("\n") if os.path.exists(f"{d}/{k[0]}.txt") else ["?"]; why.append(f"{n}: v2/{k[0]}.py drew nothing: {t[-1][:160]}"); continue
            Z=np.load(f)
            if k[1]+":v" not in Z: why.append(f"{n}: v2/{k[0]}.py no longer draws it"); continue
            V=np.round(Z[k[1]+":v"].astype(float),4); T_=Z[k[1]+":f"].astype(np.int32); o,ot=L.G[k]
            if len(T_)<=len(ot)*1.2 or k[1]+":e" not in Z: why.append(f"{n}: its script does not mesh it finer, it is made of flats or of a mesh"); continue
            v,f=Z[k[1]+":cv"].astype(float),Z[k[1]+":cf"]
            if v.shape!=o.shape or f.shape!=ot.shape or (f!=ot).any() or abs(v-o).max()>.002: why.append(f"{n}: v2/{k[0]}.py draws another shape by now than v2/out has: at the ordinary fineness its mesh is not the same"); continue
            e=float(Z[k[1]+":e"]); a=off(o,V,T_,1.5*e+.004); b=off(V,o,ot,1.5*L.H[k][1]+.02)      # the corners of the coarse mesh lie on the true skin, so they must lie on the finer one, to its own chord error; and nothing new may stand off the coarse one
            if a or b: why.append(f"{n}: v2/{k[0]}.py draws another shape by now than v2/out has ({a} corners of the old one and {b} of the new one lie off the other)"); continue
            old=L.G[k]; L.shape(k,V,T_); _C.pop(k,None)
            if own_solid(k) is None: L.G[k]=old; L.shape(k,*old); _C.pop(k,None); why.append(f"{n}: the finer mesh is not closed"); continue
            new.add(k)
            for i in L.at[k]: p=L.P[i]; h,e,box=L.H[k]; p.update(e=e,sig=hashlib.md5(h+(np.round(p["T"],4)+0.).tobytes()).digest())
    finally: shutil.rmtree(d,ignore_errors=True)
    for c in(_Q,_D,_T): c.clear()
    return new,why
def moving(j,mods=None,where=("",""),say=print,finer=None):
    """coarse: points on every skin, every degree. fine: the solids, only the pairs and angles that came close"""
    t0=time.time(); limb,squeezed,lines,no=motions(*where,say); g=np.array([L.group[L.P[i]["k"]] for i in range(L.N)]); soft_=lambda i:bool((L.P[i]["k"] in L.soft)); soft=lambda i:i in limb or soft_(i); lay=str((LAY.K_TRUN,LAY.K_EYE,LAY.A_TRUN,LAY.A_EYE,LAY.KNEE["axis"],LAY.ANKLE["axis"],json.dumps(MOTIONS,sort_keys=True))); A=[]
    G=[q for q in dict.fromkeys(g.tolist())]
    for n_,a in enumerate(G):
        for b in G[n_+1:]:
            which=between(a,b); Ia,Ib=np.where(g==a)[0],np.where(g==b)[0]
            if not which: continue
            X=parts_of("knee",5.) if which!="ankle" else [0.]; Z=parts_of("ankle",5.) if which!="knee" else [0.]; C=np.array([[L.box[Ia]@(M:=relp(x,z,a,b))[:,:3].T+M[:,3] for z in Z] for x in X]); pad=sum(np.linalg.norm(np.diff(C,axis=e),axis=-1).max((0,1,3))/2 for e in(0,1) if C.shape[e]>1)+.9; lo,hi=C.min((0,1,3)),C.max((0,1,3))
            for k,i in enumerate(Ia): A+=[(int(i),int(q),which) for q in Ib[((L.lo[Ib]-pad[k]<=hi[k])&(L.hi[Ib]+pad[k]>=lo[k])).all(1)] if mods is None or L.P[i]["k"][0] in mods or L.P[q]["k"][0] in mods]
    if A: K_=sorted({L.P[i]["k"] for a in A for i in a[:2]}); [DOTS.__setitem__(k,v) for k,v in zip(K_,many(dots,K_,j))]; A.sort()
    say(f"  {len(A)} pairs whose boxes meet on the way, {sum(map(len,DOTS.values()))} points on their skins, {time.time()-t0:.0f} s",flush=True); tris=lambda i:len(L.G[L.P[i]["k"]][1]); pts=lambda i:len(DOTS[L.P[i]["k"]])
    near=shared(job_near,A,[key("near3",L.P[a[0]]["sig"],L.P[a[1]]["sig"],g[a[0]],g[a[1]],a[2],lay) for a in A],j,lambda a:(pts(a[0])+pts(a[1]))*(9 if a[2]=="both" else 1)); C={a:X for a,X in zip(A,near) if X}
    say(f"  {len(C)} pairs could touch somewhere, {time.time()-t0:.0f} s",flush=True); limp={(L.kind(i),L.kind(q)) for i,q,_ in C if soft(i) or soft(q)}; rows,bad_=touches(where[1],mods); no+=bad_; said_,bad_=stops(rows,j,lay); lines+=said_; no+=bad_; own_={tuple(sorted((i,q))) for _,_,z,I,J,_ in rows if "joint" in z for i in I for q in J}      # a declared stop is judged there, over the whole bend and by what it says, and not a second time as a strike
    hard=[a for a in C if not soft(a[0]) and not soft(a[1]) and tuple(sorted(a[:2])) not in own_]; B=[(*a,tuple(C[a][z:z+24])) for a in hard for z in range(0,len(C[a]),24)]      # in lots, so that no pair alone keeps the others waiting
    Y=shared(job_bend,B,[key("bend6",L.P[a[0]]["sig"],L.P[a[1]]["sig"],g[a[0]],g[a[1]],a[2:],lay) for a in B],j,lambda a:len(a[3])*(tris(a[0])+tris(a[1])+2000)); K2={}; un=set(); W={}; tight=set()
    hands=collections.defaultdict(lambda:[3,set()])                       # drive -> the hands of thread that clear everything on its screw
    def thread(a,x):
        for i,q in((a[0],a[1]),(a[1],a[0])):
            if L.P[i]["k"] in(("kdrive","screw"),("adrive","screw")): h=hands[L.kind(i)]; h[0]&=x[4]; x[4]<3 and h[1].add((x[4],L.kind(q)))
    for a,x in zip(B,Y):
        if x is None: un.add((a[2],L.kind(a[0]),L.kind(a[1]))); continue
        W[a[:3]]=max(W.get(a[:3],(0.,0.,0.)),x[:3])
        if x[3]: tight.add(a[:3])
        thread(a,x)
    slide=sorted(a for a in tight if a[2]!="both"); tight-=set(slide)      # these stay in touch, as a shaft in its bore does: poses ten times closer, nearer to one another than the meshes are to the true shape
    barred={k for k,(h,_) in hands.items() if h==0}; slide=[a for a in slide if not barred&{L.kind(a[0]),L.kind(a[1])}]      # a screw no one way of turning clears is refused already, however close one looks
    if slide:
        B3=[(*a,tuple(C[a][z:z+2]),CLOSE) for a in slide for z in range(0,len(C[a]),2)]; say(f"  {len(slide)} pairs stay in touch: {len(B3)} lots of closer poses, {time.time()-t0:.0f} s",flush=True)
        for a,x in zip(B3,shared(job_bend,B3,[key("bend6",L.P[a[0]]["sig"],L.P[a[1]]["sig"],g[a[0]],g[a[1]],a[2:],lay) for a in B3],j,lambda a:tris(a[0])+tris(a[1])+2000)): W[a[:3]]=max(W[a[:3]],x[:3]); thread(a,x)
    for k,(h,who) in hands.items():
        if h==0: no.append(f"{k}: no one way of turning it clears all that rides on it: "+"; ".join(f"{q} needs {({2:'a right-hand',1:'a left-hand',0:'neither'})[b]} thread" for b,q in sorted(who)[:6]))
        elif who: lines.append(f"TURNED WITH ITS NUT: {k}, {'right' if h&2 else 'left'}-hand thread of 4 mm, one way for all that rides on it")
    named_=lambda A:sorted(collections.Counter((w,*sorted((L.kind(i),L.kind(q)))) for i,q,w in A).items())
    fate={}; again=dict(asked=0,gone=0,stay=0,not_finer=0,kinds=[],why=[]); R2=sorted(a for a,x in W.items() if rub(*a[:2])<x[0]<=AGAIN)
    if R2 and finer:
        new,why=redraw({L.P[i]["k"] for a in R2 for i in a[:2]},*finer); flat=lambda k:any(q.startswith("/".join(k)+": its script does not mesh it finer") for q in why); good=lambda i:L.P[i]["k"] in new or flat(L.P[i]["k"]); R3=[a for a in R2 if good(a[0]) and good(a[1]) and (L.P[a[0]]["k"] in new or L.P[a[1]]["k"] in new)]      # both pieces finer; one that cannot be drawn finer is taken as it is
        again.update(asked=len(R2),kinds=sorted("/".join(k) for k in new),why=why)
        say(f"  {len(R2)} pairs with a small bite: {len(new)} kinds drawn finer, {time.time()-t0:.0f} s",flush=True); B2=[(*a,tuple(C[a][z:z+8])) for a in R3 for z in range(0,len(C[a]),8)]
        Y2=shared(job_bend,B2,[key("bend6",L.P[a[0]]["sig"],L.P[a[1]]["sig"],g[a[0]],g[a[1]],a[2:],lay) for a in B2],j,lambda a:len(a[3])*(tris(a[0])+tris(a[1])+2000)); W2={}
        for a,x in zip(B2,Y2): W2[a[:3]]=None if x is None or W2.get(a[:3],0) is None else max(W2.get(a[:3],(0.,0.,0.)),x[:3])
        for a in R2:
            x=W2.get(a)
            if x is None: fate[a]=" [NOT LOOKED AT FINER]"; again["not_finer"]+=1; continue      # it stays refused as it was
            W[a]=x; again["stay" if x[0]>rub(*a[:2]) else "gone"]+=1; fate[a]=" [stays with finer meshes]"
    for (i,q,w),x in W.items():
        if x[0]>rub(i,q): z=K2.setdefault((w,*sorted((L.kind(i),L.kind(q))),fate.get((i,q,w),"")),[0,0.,""]); z[0]+=1; z[1],z[2]=max((z[1],z[2]),(x[0],f"{x[1]:.4g}" if w=="knee" else f"{x[2]:.4g}" if w=="ankle" else f"knee {x[1]:.4g} ankle {x[2]:.4g}"))
    def against(i,there,W,P,skip,joint,x,how):
        """piece i, standing as the solid there with its box corners W, against every stiff piece in its place P; only what is more than at rest counts"""
        a=solid(i)
        for q in range(L.N):
            if q in skip or soft(q): continue                            # what bends or is squeezed itself is not judged against its like
            Q=P[g[q]]; E=L.box[q]@Q[:,:3].T+Q[:,3]
            if (E.min(0)>W.max(0)).any() or (E.max(0)<W.min(0)).any(): continue
            b=solid(q)
            if a is None or b is None: un.add((joint,L.kind(i),L.kind(q))); continue
            v=(there^b.transform(Q)).volume()-max(0.,(a^b).volume())
            if v>RUB: k=(f"{joint}, {how},",L.kind(i),L.kind(q)); c=K2.setdefault(k,[0,0.,f"{x:g}"]); c[0]+=1; c[1]=max(c[1],v)
    # a declared slide must go with what pushes it, neither into it (that is a clash) nor ahead of it
    for n,m in MOTIONS.items():
        if "after" in m:                                                 # what takes a leaf along must touch it from its number on
            for k,by in m["taken"]:
                I,B_=L.at[tuple(k.split("/",1))],L.at[tuple(by.split("/",1))]; far=[]
                for x in [x for x in span("knee") if x>m["after"]][::4]: M=rel("knee",float(x),0.,n,L.group[tuple(by.split("/",1))]); far.append((min((solid(i).transform(M).min_gap(solid(q),5.) for i in I for q in B_ if solid(i) is not None and solid(q) is not None),default=5.),x))
                if far and max(far)[0]>TOUCH: no.append(f"motion '{n}': {by} does not touch {k} at knee {max(far)[1]} (gap {max(far)[0]:.2f} mm{' or more' if max(far)[0]>=5 else ''}): it cannot take it along")
            continue
        T=np.array(m["table"],float); I=np.where(g==n)[0]; by=L.at[m["by"]] if m["by"] else []; gb=L.group[m["by"]] if by else None; far=[]
        for x in span(m["joint"])[::4] if by else []:
            if abs(np.interp(x+.5,*T.T)-np.interp(x-.5,*T.T))<.01: continue            # it rests against its stop here, whatever pushes it may leave
            M=rel(m["joint"],float(x),0.,n,gb); d=min((solid(i).transform(M).min_gap(solid(q),5.) for i in I for q in by if solid(i) is not None and solid(q) is not None),default=5.)
            if d>TOUCH: far.append((round(d,2),x))
        if far: no.append(f"motion '{n}': {'/'.join(m['by'])} does not touch it at {max(far)[1]} degrees (gap {max(far)[0]} mm): it runs ahead of what pushes it")
        x=float(T[np.argmax(abs(T[:,1])),0]); x=min(max(x,span(m["joint"])[0]),span(m["joint"])[-1]); P=pose(LAY,x if m["joint"]=="knee" else 0.,x if m["joint"]=="ankle" else 0.); sq=dict(squeezed.get(n,[])); ax=unit(m["axis"]); new={}
        try: new={i:shut(m,L.P[i]["k"],L.at[L.P[i]["k"]].index(i)) for i in sq}
        except Exception as e: no.append(f"motion '{n}': the closed shapes are not readable: {type(e).__name__} {e}")
        I=[i for i in sq if new.get(i) is not None]
        for u,i in enumerate(I):                                          # closed, against each other
            for q in I[u+1:]:
                v=(new[i]^new[q]).volume()
                if v>RUB: k=(m["joint"]+", closed,",L.kind(i),L.kind(q)); c=K2.setdefault(k,[0,0.,f"{x:g}"]); c[0]+=1; c[1]=max(c[1],v)
        for i,z in sq.items():
            M=np.eye(3,4); M[:,3]=ax*z; M=mul(P[m["base"]],M); a=solid(i); W=L.box[i]@M[:,:3].T+M[:,3]; there=None if a is None else a.transform(M)
            if new.get(i) is not None: there=new[i].transform(P[m["base"]]); b_=there.bounding_box(); W=np.array([b_[:3],b_[3:]])
            against(i,there,W,P,sq,m["joint"],x,"squeezed")
    for i,joint,x,there in ENDS: b_=there.bounding_box(); against(i,there,np.array([b_[:3],b_[3:]]),pose(LAY,x if joint=="knee" else 0.,x if joint=="ankle" else 0.),{i},joint,x,"bent")
    named=collections.Counter(L.kind(z) for i,q,_ in C for z in(i,q) if soft_(z)); lines+=[f"BENDS, NOT JUDGED HERE: {len(named)} soft kinds that come close to something moving: "+", ".join(sorted(named))] if named else []
    return dict(lines=lines,no=no,pairs=len(hard),slide=named_(slide),tight=named_(tight),clash=sorted(((v,k,c,at) for k,(c,v,at) in K2.items()),reverse=True),again=again,open=sorted(un),soft=sorted(limp),mods=mods,seconds=time.time()-t0)
# ------------------------------------------------------------------ what could slide or fall out of the finished leg. A list for the owners; it is no part of the order's verdict
PUSH=1.                                                                   # mm: drawn clearances are up to 0.3
def job_loose(a):
    """pushes piece i by PUSH along its own three axes, both ways, against the neighbours J, which stay. -> (the ways, leg coordinates, nobody stops; which neighbours it touches); None: open mesh"""
    i,J=a; m=solid(i); S=[solid(q) for q in J]
    if m is None: return None
    near=tuple(n for n,q in enumerate(S) if q is not None and m.min_gap(q,.1)<=.05); S=[q for q in S if q is not None]; need=min(.3,.02*m.volume()); out=[]; base=[max(0.,(m^q).volume()) for q in S]
    for x in range(6):
        d=L.P[i]["T"][:,x//2]*(1-2*(x%2))*PUSH; c=m.translate(d.tolist())
        if not any((c^q).volume()-b>need for q,b in zip(S,base)): out.append((np.round(d,2)+0.).tolist())
    return out,near
def loose(O,mods,j):
    t0=time.time(); I=[i for i in range(L.N) if L.P[i]["k"][0] in mods and not (L.P[i]["k"] in L.soft)]; nb=collections.defaultdict(list); [(nb[a].append(b),nb[b].append(a)) for a,b in meets(range(L.N),PUSH)]
    tied={k for k,(w,_) in O.fits.items() if w!="soft"}; held=[i for i in I if any(tuple(sorted((L.kind(i),L.kind(q)))) in tied for q in nb[i])]; s=set(held); A=[(i,nb[i]) for i in I if i not in s]
    metal=re.compile("solder|gold|copper|nickel|brass|tin"); hot={q.split("[")[0] for t in O.steps.values() if t.get("way")=="soldered" for q in t.get("add",[]) if not q.startswith("bench:")}
    B_=[(i,tuple(q for q in J if metal.search(L.mat[L.P[q]["k"]])),O.solder[L.P[i]["k"][0]]) for i,J in A if L.kind(i) in hot and L.P[i]["k"][0] in O.solder]
    on={a[0] for a,x in zip(B_,shared(job_solder,B_,[key("solder1",L.P[a[0]]["sig"],*[L.P[q]["sig"] for q in a[1]],a[2]) for a in B_],j,lambda a:len(a[1]))) if x}; A=[a for a in A if a[0] not in on]; beside=collections.Counter(L.kind(a[0]) for a in B_ if a[0] not in on)
    X=shared(job_loose,A,[key("loose2",L.P[a[0]]["sig"],*[L.P[q]["sig"] for q in a[1]]) for a in A],j,lambda a:len(a[1])); K2={}; un=set()
    said={}
    for x,t in O.steps.items():                                          # what the record says about how a kind is held
        for q in t.get("add",[]):
            if not q.startswith("bench:"): said.setdefault(q.split("[")[0],[]).append((x," ".join(str(t.get(c) or "") for c in("way","why","because","hand"))))
    def word(k):
        M,n=k.split("/",1); row=((O.J.get(M) or {}).get("kinds",{}).get(n) or {})
        for x,t in said.get(k,[])+[("its row",json.dumps([row.get("does"),row.get("made")]))]:
            q=HELD.search(t)
            if q: return f"'{q[0].lower()}' in {x}"
    for (i,J),x in zip(A,X):
        if x is None: un.add(L.kind(i))
        elif x[0]: q=K2.setdefault(L.kind(i),dict(ways=[],near=collections.Counter(),alone=0)); q["ways"].append(x[0]); q["near"].update({L.kind(J[n]) for n in x[1]}); q["alone"]+=not x[1]
    kinds={k:dict(v,near=[a for a,_ in v["near"].most_common(3)],word=word(k)) for k,v in sorted(K2.items())}
    return dict(kinds=kinds,fits=len(held),solder=len(on),beside=dict(beside),n=len(I),open=sorted(un),seconds=time.time()-t0)
HELD=re.compile(r"solder\w*|glu(?:e|ed|ing)\b|bond\w*|cement\w*|epoxy|adhesive|weld\w*|braz\w*|crimp\w*|press(?:ed)? (?:in|into|on)\w*|poured|potted|potting|moulded|resin|riveted",re.I)
def loose_of(v): return "floats" if v["alone"] and not v["word"] else "no fit declared" if v["word"] else "really loose"
def show_loose(R,full):
    T=collections.defaultdict(collections.Counter); [T[k.split("/")[0]].update({loose_of(v):len(v["ways"])}) for k,v in R["kinds"].items()]; S=("floats","really loose","no fit declared")
    out=[f"FREE TO MOVE {PUSH:g} mm in the finished leg (a list for the owners, no part of the verdict): {sum(len(v['ways']) for v in R['kinds'].values())} of {R['n']} stiff pieces, {len(R['kinds'])} kinds; {R['fits']} more are held by a declared press, thread, weld, solder, glue or moulding, {R['solder']} lie on metal they are soldered to; {R['seconds']:.0f} s",f"{'pieces by section':18}{'floats':>10}{'really loose':>14}{'no fit':>10}"]+[f"{m:18}{t[S[0]]:>10}{t[S[1]]:>14}{t[S[2]]:>10}" for m,t in T.items()]
    if R["beside"]: out.append(f"SOLDERED TO NOTHING: {sum(R['beside'].values())} pieces arrive soldered and lie on no metal: "+", ".join(f"{k} x{n}" for k,n in sorted(R["beside"].items())))
    for S_,what in zip(S,("FLOATS: pieces of these kinds touch nothing within 0.05 mm, and the record names no solder, glue, weld or press","REALLY LOOSE: it touches others, but nothing in the record holds it","NO FIT DECLARED: the record says it is soldered, glued, pressed .., but no fit does: one line in 'fits' for each kind settles it")):
        for m in T:
            q=[(k,v) for k,v in R["kinds"].items() if k.startswith(m+"/") and loose_of(v)==S_]
            if q: out.append(f"{what if m==next(m for m in T if T[m][S_]) else '  ..'}: {m}, {sum(len(v['ways']) for _,v in q)} pieces of {len(q)} kinds"); q=q if full else q[:6]
            out+=[f"  {k} x{len(v['ways'])}: "+(f"{v['word']}, " if v["word"] else "")+f"free {max(map(len,v['ways']))} of 6 ways, "+(f"{v['alone']} touch nothing; " if v["alone"] else "")+("touches "+", ".join(v["near"]) if v["near"] else "") for k,v in q]
    return out+(["  open meshes, not pushed: "+", ".join(R["open"])] if R["open"] else [])
# ------------------------------------------------------------------ what is said
SORTS=["gap","record","no reason","names","missing","twice","bench","not in place","tool left inside","mesh","share space","unjudged","fits","squeeze","holds","tails","stiff","turned home","blocked","floats","tool","hand"]
def table(R):
    T=R["table"]; w=("proven","way found","made there","not judged","excused","first","untested","refused"); out=[f"{'moves by section':18}"+"".join(f"{q:>10}" for q in w)+f"{'pieces':>10}{'refusals':>10}"]; row=lambda n,t:f"{n:18}"+"".join(f"{t[c]:>10}" for c in CLASSES)+f"{t['pieces']:>10}{t['refusals']:>10}"
    out+=[row(M,t)+("" if t["record"] else "   no record yet") for M,t in T.items()]; return out+[row("all",{c:sum(t[c] for t in T.values()) for c in (*CLASSES,"pieces","refusals")})]
def show(R,full):
    out=table(R)+["OPEN POINT, not proven: "+q for q in R["open"]]+[""]; no=R["no"]
    out.append(f"{', '.join(R['mods'])}: {R['moves']} moves: {R['proven']} proven in and out with tool and hand; {len(R['found'])} more that came with a reason, way found by the program; {len(R['reason'])} not judged (a reason, and no way tried or none found); {len(R['flex'])+len(R['track'])} stiff pieces excused ({len(R['flex'])} flex as far as their row says, {len(R['track'])} balls into a closed track); {R['first']} first on their bench; {R['lonely'][1]} with neighbours not tested; {R['blocked']} refused, {R['stiff']} of them stiff pieces with a soft reason; {R['swings'][0]} turns and slides on the bench, {R['swings'][1]} refused")
    out.append(f"{len(no)} refusals of all sorts; widest bite below the limit {R['thin']:.2f} mm; {R['seconds']:.0f} s")
    if R["whole"]: out.append(f"finished leg: {R['leg']} pieces; {'equals' if R['equal'] else 'DOES NOT EQUAL'} v2/out, piece for piece")
    for x,n,v,mm in R["pressed"]: out.append(f"SPRING PRESSED: {x}: {n} {v:.2f} of the {mm:g} mm its row lets it give")
    for h in R["holds"]: out.append(f"HELD: {', '.join(h['held'])} by {h['by']} ({h['how']}): "+("strikes nothing" if h["strikes_mm"] is None else f"strikes after {h['strikes_mm']:.2f} mm, {h['behind_mm']:.2f} mm behind it, {h['area_mm2']:.1f} mm2")+f"; its spring pushes {h['spring']['pushes']}"+(f"; reason: {h['reason']}" if h["reason"] else ""))
    if R["noseal"]: out.append(f"NO SQUEEZED RING, as the record says, not tested: "+"; ".join(f"{k}: {v}" for k,v in sorted(R["noseal"].items())))
    if R["dry"]: out.append(f"MAY SEAL NOTHING: {len(R['dry'])} rubber kinds are drawn squeezed by 0.05 mm at most, and no row gives their free size, gap and squeeze: {', '.join(R['dry'])}")
    if R["lonely"][1]: out.append(f"NEIGHBOURS NOT TESTED: {R['lonely'][1]} moves onto the leg, steps {', '.join(R['lonely'][0] if full else R['lonely'][0][:10])}{'' if full or len(R['lonely'][0])<11 else ' ..'}. Without order/main.json they were tried only against this module's own pieces: {R['alone']} of them met nothing there. They are not proven and not counted as proven")
    if R["allowed"]: out.append(f"BITES INSIDE THE ALLOWANCE {len(R['allowed'])}, taken for the screw's own thread: width, limit"); out+=[f"  {s}: {a} in {b}: {w:.2f} mm, limit {l:.2f}" for s,a,b,w,l in (R["allowed"] if full else R["allowed"][:8])]+([f"  .. and {len(R['allowed'])-8} more (-v)"] if len(R["allowed"])>8 and not full else [])
    if R["notool"]: out.append(f"{R['notool']} benches came with a tool for a screw head: not tested there, give the screw its own step")
    if R["later"]: out.append(f"tool and hand not yet asked for {R['later']} moves: they have no way in")
    for s in SORTS+sorted({q[2] for q in no}-set(SORTS)):
        r=[q for q in no if q[2]==s]; n=len(r) if full else 8
        if r: out.append(f"{s.upper()} {len(r)}"); out+=[f"  {q[1] or q[0]}: {q[3]}" for q in r[:n]]+([f"  .. and {len(r)-n} more (-v)"] if len(r)>n else [])
    if R["found"]: out.append(f"WAY FOUND BY THE PROGRAM: {len(R['found'])} stiff moves whose step gives only a reason pass straight all the same, hand included: "+", ".join(f"{k} {n}" for k,n in collections.Counter(q[2] for q in R["found"]).items())); out+=[f"  {a} {b} along {d}" for a,_,_,b,_,d in (R["found"] if full else R["found"][:6])]
    if R["made"]["reached"]: out.append(f"MADE WHERE IT IS, THE TOOL REACHES IT: {len(R['made']['reached'])} joints or castings: "+", ".join(f"{k} x{n}" for k,n in collections.Counter(q[2] for q in R["made"]["reached"]).items())); out+=[f"  {a} {b}: {c}, coming along {[round(float(v),2) for v in d]}" for a,b,c,d in (R["made"]["reached"] if full else R["made"]["reached"][:4])]
    if R["made"]["said"]: out.append("MADE WHERE IT IS, AS THE RECORD SAYS, NOT TESTED: "+", ".join(f"{n} {k}" for k,n in R["made"]["said"].items()))
    if R["reason"]:
        g={}; [g.setdefault((r[2],r[0],r[5]),[]).append(r[3]) for r in R["reason"]]; G=list(g.items())
        out.append(f"NOT JUDGED, only a reason: {len(R['reason'])} moves, {dict(collections.Counter(r[2] for r in R['reason']))}"); out+=[f"  {k[1]}: {k[0]}, {v[0]}"+(f" and {len(v)-1} more" if len(v)>1 else "")+f": {k[2] or 'NO REASON'}" for k,v in (G if full else G[:6])]
        c=collections.Counter(q[0] for q in R["unjudged"]); g={}; [g.setdefault((q[3],q[1],q[4],q[2],q[7]),[]).append(q) for q in R["unjudged"] if q[0]=="stiff"]
        out.append(f"  of these: {c['comes into being where it is']} come into being where they are (solder, gold, paint, grease, resin), {c['soft']} are soft, {c['soft with stiff parts']} are soft benches with stiff parts, {c['stiff']} are STIFF AND HAVE NO STRAIGHT WAY: each needs a way, or a reason that a visitor can read"); out+=[f"    {M}: {k} x{len(v)}, {w}, {st}: {why_ or 'NO REASON'}" for (M,k,w,st,why_),v in sorted(g.items())]
        if R["carried"]: out.append(f"  of these, {len(R['carried'])} soft benches that carry stiff pieces: "+", ".join(f"{r[0]} {r[3]}" for r in R["carried"]))
    if R["track"]: out.append(f"STIFF, EXCUSED: {len(R['track'])} balls into a closed track: "+"; ".join(f"{k} x{n}: {w}" for (k,w),n in collections.Counter((r[0],r[5]) for r in R["track"]).items()))
    if R["flex"]: out.append(f"STIFF, EXCUSED: {len(R['flex'])} pieces flex, swept along their way: step, piece, bite used of the flex their row states"); out+=[f"  {a} {b}: {u:.2f} of {f:g} mm" for a,b,f,u in (R["flex"] if full else R["flex"][:8])]+([f"  .. and {len(R['flex'])-8} more (-v)"] if len(R["flex"])>8 and not full else [])
    for s,u,b in R["held"]: out.append(f"  held by hand, not resting: {s} until {u}: {b}")
    for s,n,b in R["stays"]: out.append(f"  stays where it is while its bench moves, as the record says: {s}: {', '.join(n)}: {b}")
    for s,n,b in R["tails"]: out.append(f"  tied back, not judged: {s}, {n}: {b}")
    return out
def stale(why):
    """why kinds could not be judged with finer meshes: one line for each section whose drawing is newer than its build, then the other reasons"""
    old=collections.defaultdict(list); rest=[]
    for q in why: n,t=q.split(": ",1); old[n.split("/")[0]].append(n.split("/",1)[1]) if "draws another shape by now" in t or "no longer draws it" in t else rest.append(q)
    return [f"  BUILD FIRST, THEN JUDGE AGAIN: {M}: v2/{M}.py was changed after its last build, so its small bites could not be looked at finer; that says nothing against the shapes: {', '.join(k)}" for M,k in sorted(old.items())]+["  not drawn finer: "+q for q in rest]
def show_moving(R):
    big=[q for q in R["clash"] if q[0]>MIN]; w_=lambda q:f"  {q[0]:.2f} mm3 at {q[1][0].replace('both','')+' ' if q[1][0]!='both' else ''}{q[3]}: {q[1][1]} | {q[1][2]} (x{q[2]}){q[1][3] if len(q[1])>3 else ''}"; ag=R["again"]
    return [f"Bending, knee 0 to {ends('knee')[1]:g} and ankle {ends('ankle')[0]:g} to {ends('ankle')[1]:g}, every pair of the two angles"+(f", only pairs with {', '.join(R['mods'])}" if R["mods"] else "")+f": {R['pairs']} stiff pairs could touch somewhere and were tried as solids; {len(R['clash'])} kinds of clash, {len(R['clash'])-len(big)} of them light rubs ({RUB:g} to {MIN:g} mm3); {sum(n for _,n in R['slide'])} pairs stay in touch and were judged pose by pose, nowhere more than {CLOSE:g} mm of movement from a tried pose, which is as close as the meshes are to the true shape; {sum(n for _,n in R['tight'])} pairs with both joints in them only every {2*HOP:g} mm; the others are clear throughout; {len(R['open'])} unjudged (open mesh); {len(R['soft'])} pairs of kinds with something soft in them, not judged; {R['seconds']:.0f} s"]+R["lines"]+([f"JUDGED POSE BY POSE, in touch all the way: "+", ".join(f"{m} {n}" for m,n in sorted(collections.Counter(m for (w,a,b),n in R["slide"] for m in sorted({a.split("/")[0],b.split("/")[0]}) for _ in range(n)).items()))+" (a pair of two sections counts under both)"]+[f"  {w}: {a} | {b} x{n}" for (w,a,b),n in R["slide"]] if R["slide"] else [])+[f"ONLY EVERY {2*HOP:g} mm, both joints: {a} | {b} x{n}" for (w,a,b),n in R["tight"]]+["OPEN POINT, not proven: "+q for q in OPEN]+[f"{'STOP' if ' touches' in q.split(':')[0] else 'MOTION'} REFUSED: {q}" for q in R["no"]]+[w_(q) for q in big]+([f"SMALL BITES LOOKED AT AGAIN with finer meshes: {ag['asked']} pairs with {RUB:g} to {AGAIN:g} mm3: {ag['gone']} were only the mesh and are gone, {ag['stay']} stay and are real, {ag['not_finer']} could not be drawn finer and stay refused"]+stale(ag["why"]) if ag["asked"] else [])+(["LIGHT RUBS, refused too"+("" if ag["asked"] else "; not looked at again with finer meshes (--finer does)")] if len(big)<len(R["clash"]) else [])+[w_(q) for q in R["clash"] if q[0]<=MIN]+[f"  unjudged: {w}: {a} | {b}" for w,a,b in R["open"]]
def main(argv=None):
    global L,LAY,KNOWN,USED,FRESH
    A=argparse.ArgumentParser(); A.add_argument("mod",nargs="*"); A.add_argument("-j",type=int,default=3); A.add_argument("-v",action="store_true"); A.add_argument("--write",action="store_true"); A.add_argument("--fresh",action="store_true"); A.add_argument("--carried",default="",help="the run whose answers lie in --cache: the quick form, which is no proof"); A.add_argument("--moving",action="store_true"); A.add_argument("--loose",action="store_true"); A.add_argument("--steps",action="store_true"); A.add_argument("--finer",action="store_true"); A.add_argument("--scripts"); A.add_argument("--json")
    A.add_argument("--out",default=ROOT+"/v2/out"); A.add_argument("--mesh",default=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out"))); A.add_argument("--order",default=HERE); A.add_argument("--cache",default=WORK+"/prove.cache"); a=A.parse_args(argv); t0=time.time()
    import importlib.util; sp=importlib.util.spec_from_file_location("layout",ROOT+"/v2/layout.py"); LAY=importlib.util.module_from_spec(sp); sp.loader.exec_module(LAY)
    if not os.path.isdir(a.mesh) or not os.listdir(a.mesh): a.mesh=ROOT+"/v2/mesh"
    L=Leg(a.out,a.mesh,a.order); have=sorted({k[0] for k in L.kinds},key=lambda m:MODS.index(m) if m in MODS else 99); mods=[m for m in a.mod if m!="all"] or have; bad=[m for m in mods if m not in have]
    if set(bad)&{m for m,_ in L.lost}: sys.exit("NOT PROVEN: "+"; ".join(t for m,t in L.lost if m in bad))
    if bad: sys.exit(f"no module {bad}; there are {have}")
    KNOWN=known(a.cache) if not a.fresh else {}; USED=set(); FRESH=[0]; SAVED[:]=[time.time(),a.cache]
    q=np.zeros((3,3)); r=raster(q,np.zeros((1,3),np.int32),0.,0.,1.,2,2,1.); struck(r,r,0.,r,r,0.,0,0.,NONE); square(r)      # compiled once, before the processes part
    print(f"{L.N} pieces, {len(L.G)} kinds, {len(KNOWN)} verdicts known, {time.time()-t0:.0f} s",flush=True); print(*L.softsay,sep="\n",flush=True); ok=True; text=[]; R=None; group=dict(L.group); motions(a.out,a.order,print); points=list(OPEN); MOTIONS.clear(); L.group.clear(); L.group.update(group)      # what the declared motions leave open
    if a.steps or a.write or not (a.moving or a.loose): R=prove(Order(a.order,mods),mods,a.j); points+=[f"{sum(map(len,R['made']['bare'].values()))} pieces are soldered or poured where they are, and their steps name no tool that should reach them: {', '.join(R['made']['bare'])}"] if R["made"]["bare"] else []; points+=[f"{len(R['grips'])} kinds hold something, by their names, and no line under 'holds' says what: {', '.join(R['grips'])}"] if R["grips"] else []; R["open"]=points; text+=show(R,a.v); ok&=not R["no"] and not points and not R["lonely"][1]
    if L.lost:
        text+=[f"SECTION MISSING: {t}" for _,t in L.lost]
        if len(mods)>=len(have) or a.moving or a.loose: ok=False         # who asks for the whole leg gets no verdict on a part of it
    B=moving(a.j,a.mod and [m for m in a.mod if m!='all'] or None,(a.out,a.order),finer=(a.mesh,a.scripts) if a.finer else None) if a.moving else None
    if B: text+=show_moving(B); ok&=not B["clash"] and not B["open"] and not B["no"] and not OPEN
    F=loose(Order(a.order,mods),mods,a.j) if a.loose else None
    if F: text+=show_loose(F,a.v)
    if R:                                                                # for the page; order/proof.json only together with PROOF.md
        J=json.dumps(dict(about="Moves of the order by section, made by order/prove.py. A drawing: nothing has been built. 'refusals' counts lines of every sort, not moves.",program=hashlib.sha256(open(__file__,"rb").read()).hexdigest()[:12],whole_leg=R["whole"],equals_v2_out=R.get("equal"),proven=bool(ok),missing_sections=[m for m,_ in L.lost],open_points=points,sections=R["table"]),indent=1)
        for q in ([WORK+"/proof.json"] if os.path.abspath(a.out)==ROOT+"/v2/out" else [])+([HERE+"/proof.json"] if a.write else []): open(q,"w").write(J+"\n")
    if a.json: open(a.json,"w").write(json.dumps(dict(about="made by order/prove.py; a drawing, nothing has been built",program=hashlib.sha256(open(__file__,"rb").read()).hexdigest()[:12],proven=bool(ok) if (R or B) and not a.carried else None,quick=a.carried and dict(carried_from=a.carried,answers=ASKED[0],made_now=FRESH[0],steps_again=R["anew"] if R else [],nothing_refused=bool(ok)),modules=a.mod or "all",missing_sections=[m for m,_ in L.lost],open_points=points,steps=R and dict(whole_leg=R["whole"],equals_v2_out=R.get("equal"),sections=R["table"],refusals=[dict(zip(("section","step","sort","text"),q)) for q in R["no"]]),bend=B and dict(pairs=B["pairs"],pose_by_pose_002=[[*k,n] for k,n in B["slide"]],pose_by_pose_02=[[*k,n] for k,n in B["tight"]],smallest_mm3=RUB,clashes=[dict(mm3=round(v,2),joint=w,a=x,b=y,times=c,at=str(at)) for v,(w,x,y,*_),c,at in B["clash"]],looked_at_again=dict(B["again"],build_first=[q.strip() for q in stale(B["again"]["why"]) if "BUILD FIRST" in q]),declared=B["lines"],refused=B["no"],unjudged=[list(q) for q in B["open"]]),loose=F and dict(kinds={k:dict(sort=loose_of(v),pieces=len(v["ways"]),touch_nothing=v["alone"],touches=v["near"],record=v["word"]) for k,v in F["kinds"].items()},open=F["open"])),indent=1,default=str)+"\n")
    print("\n".join(text)); print(f"{ASKED[0]} looks asked, {ASKED[1]} answered; {FRESH[0]} verdicts made now, {time.time()-t0:.0f} s in all"); 
    if a.carried:
        print(f"CARRIED OVER from {a.carried}: {ASKED[0]-FRESH[0]} of {ASKED[0]} answers, about pieces whose shape, place and neighbours are the same; {FRESH[0]} made now")
        if R: print(f"STEPS WHOSE WAY WAS LOOKED AT AGAIN ({len(R['anew'])}): "+(", ".join(R["anew"]) or "none"))
    print(("QUICK FORM, no proof: "+("nothing refused" if ok else "REFUSED, see above")) if a.carried else "no verdict asked for" if not R and not B and ok else "PROVEN, for the moves the solids can judge" if ok else "NOT PROVEN")
    if SEEN: save()
    if a.write: write(R,B,F)
    return 0 if ok else 1
def known(f):
    try: return pickle.load(open(f,"rb"))
    except Exception: return {}
def write(R,B,F):
    f=HERE+"/PROOF.md"; s=open(f).read() if os.path.exists(f) else ""; out=[s.split("<!-- results -->")[0].rstrip(),"","<!-- results -->","## Last run","","Written by `python order/prove.py all --moving --write`. Everything below is what the program printed.",""]
    if R:
        for M in ["main"]+R["mods"]:
            r=[q for q in R["no"] if q[0]==M]
            if M!="main" or r: out+=[f"### {M}: {'nothing refused' if not r else str(len(r))+' refusals'}",""]
            for s in SORTS+sorted({q[2] for q in r}-set(SORTS)):
                q=[x for x in r if x[2]==s]
                if q: out+=[f"{s} ({len(q)})",""]+[f"- {x[1]+': ' if x[1] else ''}{x[3]}" for x in q[:40]]+([f"- and {len(q)-40} more: `python order/prove.py {M} -v`"] if len(q)>40 else [])+[""]
        out+=["### All","","```"]+show(dict(R,no=[]),False)+["```",""]
    if B: out+=["### Bending","","```"]+show_moving(B)+["```",""]
    if F: out+=["### Free to slide or fall out at the end (a list, not a refusal)","","```"]+show_loose(F,True)+["```",""]
    open(f,"w").write("\n".join(out))
if __name__=="__main__":
    try: sys.exit(main())
    except NoVerdict as e: SEEN and save(); print(f"NO VERDICT: {e}. Nothing is said about the leg; what was answered is kept, run it again"); sys.exit(3)
