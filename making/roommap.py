"""The free room of the leg below the knee: every solid of the twelve sections, both joints through their whole travel, on a grid; then boxes tried in it in many directions.
python making/roommap.py map   writes ~/v2/frame/room.npz (about 5 minutes)     python making/roommap.py try [40x40x20 ...]   prints the places
Grid 1.5 mm. A cell is free when no piece comes nearer than 1.5 mm to its middle in any pose. Loom pieces are held still, though some bend with the joints."""
import sys,os; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0]=[H+"/analysis/leg2",H+"/v2"]
import numpy as np, scipy.ndimage as nd
import layout as L, frame as F
OUT=os.path.expanduser("~/v2/frame/room.npz"); h=1.5; O=np.array([-100.5,-66.,30.]); N=(116,88,394); MODS="socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()
SHELLS=("shell_","cord_","calf_spreader","spreader_screw","slot_rims")       # the skin itself and what hangs on it: the box may ask for it to be drawn anew
def turned(ax,d): a=np.radians(d); c,s=np.cos(a),np.sin(a); R=np.array([[c,0,s],[0,1,0],[-s,0,c]]); p=np.array([ax[0],0,ax[1]],float); return np.c_[R,p-R@p]
def poses(joint,d):
    tr,eye,ax=(L.K_TRUN,L.K_EYE,(0,500)) if joint=="k" else (L.A_TRUN,L.A_EYE,(0,92)); T=turned(ax,d); tr=np.array(tr,float); eye=np.array(eye,float)
    e=T[:,:3]@[eye[0],0,eye[1]]+T[:,3]; v=np.array([e[0],e[2]])-tr; v0=eye-tr; b=np.degrees(np.arctan2(v[0],v[1])-np.arctan2(v0[0],v0[1])); b=(b+180)%360-180; B=turned(tr,b); u=v/np.linalg.norm(v); s=np.linalg.norm(v)-np.linalg.norm(v0); return T,B,np.c_[B[:,:3],B[:,3]+s*np.array([u[0],0,u[1]])],b,s
def raster(o,G):
    from PIL import Image,ImageDraw
    b=o.bounding_box(); k0=max(0,int(np.floor((b[2]-O[2])/h))); k1=min(N[2]-1,int(np.ceil((b[5]-O[2])/h)))
    for k in range(k0,k1+1):
        z=min(max(O[2]+k*h,b[2]+1e-3),b[5]-1e-3); P=[(np.asarray(p)-O[:2])/h for p in o.slice(z).to_polygons()]
        if not P: continue
        A=np.zeros((N[1],N[0]),bool)
        for q in P:
            if len(q)>2: im=Image.new("1",N[:2]); ImageDraw.Draw(im).polygon([tuple(v) for v in q],fill=1,outline=1); A^=np.array(im)
        im=Image.new("1",N[:2]); d=ImageDraw.Draw(im); [d.line([tuple(v) for v in np.r_[q,q[:1]]],fill=1) for q in P]; G[:,:,k]|=(A|np.array(im)).T      # thin walls: the outline itself always counts
def themap():
    V={}; n=0; lost=[]; X=np.stack(np.meshgrid(*[np.arange(m) for m in N],indexing="ij"),-1)*h+O
    for m in MODS:
        M=F.Mod(m)
        for i in M.P:
            if m=="covers" and i.startswith(SHELLS): continue
            g=M.P[i]["group"]; key=(m if g in("shank","") else "move",g)
            for t in M.T(i):
                n+=1
                if i+":v" not in M.Z.files: lost.append(m+"/"+i); continue
                G=V.setdefault(key,np.zeros(N,bool)); q=M.V(i)@t[:,:3].T+t[:,3]
                try: raster(F.man(M.V(i),M.Z[i+":f"].astype(int)).transform(t),G)
                except SystemExit: k=np.round((q-O)/h).astype(int); k=k[((k>=0)&(k<N)).all(1)]; G[tuple(k.T)]=True; lost.append(m+"/"+i+" (only its points)")
        print(m,n,flush=True)
    print(n,"pieces looked at; not in the pack or open:",len(lost),sorted(set(lost))[:12]); print("groups",{k:int(v.sum()) for k,v in V.items()},flush=True)
    S={}
    for (m,g),G in V.items():
        if m!="move": S[m]=S.get(m,False)|G; continue
        j={"thigh":("k",0),"kbody":("k",1),"krod":("k",2),"foot":("a",0),"abody":("a",1),"arod":("a",2)}.get(g)
        if j is None: print("group left still:",g); S["still_"+g]=G; continue
        W=np.zeros(N,bool)
        for d in(np.arange(0,121,4) if j[0]=="k" else np.arange(-21,22,3)):
            T=poses(j[0],-float(d) if j[0]=="k" else float(d))[j[1]]; q=((X-T[:,3])@T[:,:3]-O)/h; W|=nd.map_coordinates(G.astype("f4"),np.moveaxis(q,-1,0),order=1,cval=0.)>.35
        S[g]=W
    print("knee drive tilt, forward positive",[round(poses("k",-float(d))[3],1) for d in range(0,121,4)]); print("ankle drive tilt",[round(poses("a",float(d))[3],1) for d in range(-21,22,3)])
    # a distance to filled cells ends at the centre of a cell, half a cell inside the surface: h/2 comes off wherever it stands for room (far has it on both sides, so it cancels at the skin)
    c,A,B=np.array([L.env(max(92.,z)) for z in O[2]+h*np.arange(N[2])]).T; inn=(np.abs((X[...,0]-c)/A)**L.P+np.abs(X[...,1]/B)**L.P)<=1; far=nd.distance_transform_edt(~inn)*h-nd.distance_transform_edt(inn)*h
    np.savez_compressed(OUT,grid=np.r_[O,N],far=far.astype("f4"),**S); print("written",sorted(S))
BOX=[(50,50,20),(50,50,15),(50,50,10),(45,45,20),(40,40,28),(40,40,20),(40,40,15),(40,40,10),(35,35,15),(30,30,20)]; FIN=[(144,60,9),(120,72,9),(86,50,9),(100,43,9)]
def load():
    """the map; refuses one made with another grid"""
    Z=np.load(OUT); assert Z["far"].shape==N and ("grid" not in Z.files or np.allclose(Z["grid"],np.r_[O,N])),"the map was made with another grid: run map again"; return {k:Z[k] for k in Z.files if k not in("far","grid")},Z["far"]
def rot(ax,an):
    i,j=[p for p in(0,1,2) if p!=ax]; a=np.radians(an); R=np.eye(3); R[i,i]=R[j,j]=np.cos(a); R[i,j]=-np.sin(a); R[j,i]=np.sin(a); return R
def trybox(boxes=None):
    import itertools; boxes=boxes or [tuple(int(v) for v in a.split("x")) for a in sys.argv[2:]] or BOX+FIN
    S,far=load(); print("in the map:",sorted(S)); a=np.load(H+"/v2/mesh/keep-ankle-air.npz")["v"]; a=(a if a.dtype.kind=="f" else a/1000.); air=a.min(0),a.max(0)
    E=np.array(list(itertools.product((-.5,.5),repeat=3)))
    for name,out in(("everything stays",()),("boards may move",("boards",)),("boards and cables may move",("boards","loom"))):
        full=np.any([S[k] for k in S if k not in out],0); ok=(nd.distance_transform_edt(~full)*h-h/2>=1.5)&(far<=1.8)&(np.arange(N[2])*h+O[2]>96)[None,None]; print("\n==",name,": free room",round(ok.sum()*h**3/1000),"cm3",flush=True); C={b:[] for b in boxes}
        for ax,nm in((1,"y"),(2,"z"),(0,"x")):
            for an in(range(0,90,10) if ax==1 else range(15,90,15)):
                R=rot(ax,an); mid=(np.array(N)-1)/2; A=ok; m2=mid
                if an: i,j=[p for p in(0,1,2) if p!=ax]; shp=list(N); shp[i]=shp[j]=int(np.hypot(N[i],N[j])); m2=(np.array(shp)-1)/2; A=nd.affine_transform(ok.astype("f4"),R,offset=mid-R@m2,output_shape=tuple(shp),order=1,cval=0.)>.6
                A=A.astype("u1")
                for b in boxes:
                    for pm in sorted(set(itertools.permutations(b))):
                        W=A
                        for q in sorted(range(3),key=lambda q:-pm[q]): W=nd.minimum_filter1d(W,max(1,int(np.ceil(pm[q]/h))),axis=q,mode="constant",cval=0)
                        K=np.argwhere(W)
                        for k in K[::max(1,len(K)//200)]:
                            p=(R@(k-m2)+mid)*h+O; e=nd.map_coordinates(far,(((E*np.array(pm))@R.T+p-O)/h).T,order=1,mode="nearest").max()+2.2; C[b].append((max(0.,round(float(e),1)),*np.round(p).astype(int).tolist(),pm,nm,an))
        for b in boxes:
            D=[]
            for q in sorted(C[b],key=lambda q:q[0]):
                if all(np.linalg.norm(np.subtract(q[1:4],r[1:4]))>18 for r in D): D.append(q)
            print(" ",b,"" if D else "NO PLACE",flush=True)
            for q in D[:6]: x=np.array(q[1:4]); print("      skin out by",q[0],"middle",q[1:4],"size in x y z",q[4],f"turned {q[6]} about {q[5]}" if q[6] else "","(at the ankle motor's air ring)" if ((x>air[0]-12)&(x<air[1]+12)).all() else "")
        sys.stdout.flush()
if __name__=="__main__": themap() if sys.argv[1:]==["map"] else trybox()
