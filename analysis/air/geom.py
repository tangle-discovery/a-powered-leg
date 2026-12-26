"""The air's walls, from the leg's own meshes.   python geom.py <work folder> [commit]
The lists (v2/out/*.json) and meshes (v2/mesh/*.npz) are taken out of one commit of this repository (HEAD if none is named), so that neighbours at work cannot hand over half a leg.
Every piece of all twelve modules is filled on a 0.5 mm grid, slits narrower than about 2 mm are closed (too thin for the
air to move in, and thinner than two cells), pockets that no air can reach are left out, and the skin is drawn again as one closed surface with a name for each owner.
Writes <work>/leg.obj (metres, one group a surface), <work>/labels.npz (1 mm grid of owners, for the radiation) and analysis/air/geom.json: how much skin each owner has in the drawing, how much the air sees here."""
import sys,os,json,subprocess,shutil,numpy as np
os.environ.setdefault("OMP_NUM_THREADS","2")
from numba import njit; from scipy import ndimage as nd
H=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.join(H,"..",".."); W=sys.argv[1] if len(sys.argv)>1 else os.path.expanduser("~/v2/air"); os.makedirs(W,exist_ok=True); REV=sys.argv[2] if len(sys.argv)>2 else "HEAD"
R=W+"/tree"; shutil.rmtree(R,ignore_errors=True); os.makedirs(R); g=lambda *a:subprocess.run(["git","-C",ROOT,*a],check=True,stdout=subprocess.PIPE).stdout
if os.environ.get("AIR_TREE"): subprocess.run(["tar","xf",os.environ["AIR_TREE"],"-C",R],check=True); COMMIT=REV      # on the farm there is no repository: run.sh packs the commit's files here and sends them
else: subprocess.run(["tar","x","-C",R],input=g("archive",REV,"v2/out","v2/mesh","v2/layout.py","v2/vents.json",*(["v2/gaiter_shape.py"] if b"gaiter_shape.py" in g("ls-tree","--name-only",REV,"v2/") else []),"order","analysis/leg2"),check=True); COMMIT=g("rev-parse","--short",REV).decode().strip()
sys.path.insert(0,R+"/v2"); sys.dont_write_bytecode=True; import layout as L
VAR=os.environ.get("AIR_VARIANT","drawn")     # drawn | bare (no covers at all: the most any vent can do) | a json file of openings (see cut())
LO=np.array((-100.,-98.,0.)); HI=np.array((192.,98.,862.)); h=.5; N=np.round((HI-LO)/h).astype(int)
MOD="socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()
NAMES=["air","knee_motor","knee_rod","ankle_motor","ankle_rod","frame","shin_lower","shin_upper","brow","calf_lower","calf_upper","ankle_gaiter","knee_cap","battery","drive_boards","main_board","knee_board","knee_head","ankle_block","foot","socket","loom"]+[n+"_inside" for n in("frame","shin_lower","shin_upper","brow","calf_lower","calf_upper","knee_cap","ankle_gaiter")]
ID={n:i for i,n in enumerate(NAMES)}
def owner(m,p,T):
    i,g=p["id"],p["group"]; z=T[2,3]
    if m=="kdrive": return "knee_rod" if g=="krod" else "frame" if g=="shank" else "knee_motor"
    if m=="adrive": return "ankle_rod" if g=="arod" else "frame" if g=="shank" else "ankle_motor"
    if m=="spring": return "ankle_rod"
    if m in("knee","ankle"): return dict(knee="knee_head",ankle="ankle_block")[m]
    if m=="boards": return None               # by place, below
    if m=="covers": return None
    return m
def place(m,mid):
    x,y,z=mid
    if m=="boards": return min(PCB,key=lambda b:np.linalg.norm(np.maximum(np.maximum(b[1]-mid,mid-b[2]),0)))[0]
    if z>484: return "knee_cap"
    if z<144 and x>-60 : return "ankle_gaiter"
    if x<-12: return "calf_upper" if z>316 else "calf_lower"
    return "brow" if z>438.5 else "shin_upper" if z>284 else "shin_lower"
TAB=np.array([L.env(z) for z in range(0,701)])
@njit(cache=True)
def _depth(x,y,a,b,P):
    """how far inside the outline a point lies, mm (negative outside)"""
    f=(abs(x)/a)**P+(abs(y)/b)**P; r=(x*x+y*y)**.5; return r*(f**(-1/P)-1) if f>1e-9 else min(a,b)
def depth(x,y,z): c,a,b=TAB[min(max(int(round(z)),0),700)]; return _depth(x-c,y,a,b,L.P)
@njit(cache=True)
def fill(V,F,lo,h,n,G,lab):
    """one closed piece: signed crossings along z; a column whose crossings do not cancel is left empty and counted"""
    a=np.zeros((n[0],n[1],n[2]+1),np.int16); bad=0; got=0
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
            if s!=0: bad+=1; continue
            for k in range(n[2]):
                s+=a[i,j,k]
                if s>0: G[i,j,k]=lab; got+=1
    return bad,got
def ball(A,r,grow):
    """grow or shrink a solid by about r cells (octagonal steps, small memory)"""
    s6=nd.generate_binary_structure(3,1); s18=nd.generate_binary_structure(3,2)
    for t in range(r): A=(nd.binary_dilation if grow else nd.binary_erosion)(A,s18 if t%2 else s6,border_value=0 if grow else 1)
    return A
PCB=[]     # the printed boards themselves: every small part belongs to the nearest
def load(G,rep):
    for m in MOD:
        Z=np.load(f"{R}/v2/mesh/{m}.npz"); bad=0
        if m=="boards":
            for p in json.load(open(f"{R}/v2/out/{m}.json"))["parts"]:
                for k,o in(("n1_board","drive_boards"),("mb_pcb","main_board"),("kn_pcb","knee_board"),("kp_pcb","knee_board")):
                    if p["id"]==k:
                        for t in np.array(p["T"],float).reshape(-1,3,4): V=Z[k+":v"]/1000.@t[:,:3].T+t[:,3]; PCB.append((o,V.min(0),V.max(0)))
            print("boards:",[(o,a.round().tolist(),b.round().tolist()) for o,a,b in PCB])
        for p in json.load(open(f"{R}/v2/out/{m}.json"))["parts"]:
            i=p["id"]
            if i+":v" not in Z.files: continue
            V0=Z[i+":v"].astype(float)/1000; F=Z[i+":f"].astype(np.int64)
            for t in np.array(p["T"],float).reshape(-1,3,4):
                V=V0@t[:,:3].T+t[:,3]+(1.3e-4,2.1e-4,0); a,b=V.min(0),V.max(0); mid=(a+b)/2; o=owner(m,p,t) or place(m,mid)
                if VAR=="bare" and m=="covers": continue
                ar=np.linalg.norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]),axis=1).sum()/200; rep.setdefault(o,[0,0.]); rep[o][0]+=1; rep[o][1]+=ar
                i0=np.maximum(np.floor((a-LO)/h).astype(int)-1,0); i1=np.minimum(np.ceil((b-LO)/h).astype(int)+1,N)
                if (i1<=i0).any(): continue
                sub=G[i0[0]:i1[0],i0[1]:i1[1],i0[2]:i1[2]]; bad+=fill(V,F,LO+i0*h,h,np.array(sub.shape),sub,ID[o])[0]
        print(m,"columns that do not close:",bad,flush=True); rep["open_columns_"+m]=bad
def main():
    rep={}; G=np.zeros(tuple(N),np.uint8); load(G,rep)
    if VAR.endswith(".json"): import vents; vents.cut(G,LO,h,ID,json.load(open(VAR)))
    A=ball(ball(G>0,2,True),2,False); A|=G>0; rep["slits_closed_cm3"]=float((np.count_nonzero(A)-np.count_nonzero(G))*h**3/1e3); print("slits closed, cm3:",rep["slits_closed_cm3"],flush=True)
    S=A.reshape(N[0]//2,2,N[1]//2,2,N[2]//2,2).sum((1,3,5)).astype("f4")/8                       # 1 mm: share of solid
    L=np.zeros(S.shape,np.uint8); Gg=G.reshape(N[0]//2,2,N[1]//2,2,N[2]//2,2)
    for a in range(2):
        for b in range(2):
            for c in range(2): L=np.maximum(L,Gg[:,a,:,b,:,c])
    del G,Gg,A; L[S>=.4]=np.where(L[S>=.4]>0,L[S>=.4],0); I=nd.distance_transform_edt(L==0,return_distances=False,return_indices=True); near=L[tuple(I)]; del I
    np.savez_compressed(W+"/labels.npz",solid=(S>=.4),near=near,lo=LO,h=1.)
    import pyvista as pv
    P=np.pad(S,2).astype("f4"); P=nd.gaussian_filter(P,.55); g=pv.ImageData(dimensions=P.shape,spacing=(1,1,1),origin=tuple(LO+.5-2)); g["s"]=P.ravel(order="F"); m=g.contour([.42],scalars="s",method="flying_edges"); print("triangles",m.n_cells,flush=True)
    c=m.connectivity("all"); 
    q=np.asarray(c.cell_data["RegionId"]); V=np.array(c.points if hasattr(c,"points") else m.points); F=np.array(c.cells if hasattr(c,"cells") else c.faces).reshape(-1,4)[:,1:]; vol=np.bincount(q,np.einsum("ij,ij->i",V[F[:,0]],np.cross(V[F[:,1]],V[F[:,2]])))/6; vol*=np.sign(vol[np.abs(vol).argmax()])
    n=np.bincount(q); keep=(n[q]>400)&(vol[q]>0); rep["pockets_left_out_cm3"]=float(-vol[vol<0].sum()/1e3); F=F[keep]; u,k=np.unique(F,return_inverse=True); m=pv.PolyData(V[u],np.c_[np.full(len(F),3),k.reshape(-1,3)]); del c,g,P; m=m.decimate_pro(.55,preserve_topology=True,feature_angle=60); print("after thinning",m.n_cells,flush=True)
    m=m.compute_normals(auto_orient_normals=False,consistent_normals=False,point_normals=False,split_vertices=False); V=np.array(m.points); F=m.faces.reshape(-1,4)[:,1:]; mid=V[F].mean(1); J=tuple(np.clip(np.floor(mid-LO).astype(int),0,np.array(near.shape)-1).T); lab=near[J].copy()
    # covers and frame have two faces: the one on the outline sees the room, the other the space behind it
    dep=np.array([depth(*q) for q in mid]); calf=np.isin(lab,(ID["calf_lower"],ID["calf_upper"])); lab[calf]=np.where(mid[calf,2]>300,ID["calf_upper"],ID["calf_lower"])
    for n in NAMES:
        if n+"_inside" in ID: lab[(lab==ID[n])&(dep>1.2)&(mid[:,2]>74)]=ID[n+"_inside"]
    ar=np.linalg.norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]),axis=1)/200
    with open(W+"/leg.obj","w") as f:
        f.write("".join(f"v {a:.5f} {b:.5f} {c:.5f}\n" for a,b,c in V/1000))
        for i,nm in enumerate(NAMES):
            k=lab==i
            if i==0 or not k.any(): continue
            f.write(f"g {nm}\n"+"".join(f"f {a} {b} {c}\n" for a,b,c in F[k]+1))
    o=dict(commit=COMMIT,made_from=subprocess.run([sys.executable,"-c","import leg;print(leg.fingerprint())"],cwd=R+"/analysis/leg2",stdout=subprocess.PIPE,text=True).stdout.strip(),variant=os.path.basename(VAR),grid_mm=h,note="skin_drawn_cm2 counts every face of every piece, the insides of motors and cells too; skin_in_air_cm2 is what the air can touch here",
        surfaces={n:dict(pieces=rep.get(n,[0,0])[0],skin_drawn_cm2=round(rep.get(n,[0,0])[1],1),skin_in_air_cm2=round(float(ar[lab==i].sum()),1)) for i,n in enumerate(NAMES) if i},**{k:v for k,v in rep.items() if not isinstance(v,list)})
    json.dump(o,open(W+"/geom.json","w"),indent=1)
    for k,v in o["surfaces"].items(): print(k,v)
    print({k:v for k,v in o.items() if k!="surfaces"})
if __name__=="__main__": main()
