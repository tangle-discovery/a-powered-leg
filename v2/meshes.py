"""python v2/meshes.py pack      ~/v2/out/*.npz  ->  v2/mesh/*.npz (small: points to 0.001 mm, normals to 1/127)
python v2/meshes.py unpack    the other way round: a fresh box can look, check and render at once, without building all twelve modules
V2_OUT names another folder than ~/v2/out, here and in kit, check, peek, quick and sec"""
import sys,os,glob,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); O=os.path.expanduser(os.environ.get("V2_OUT") or "~/v2/out"); M=os.path.join(H,"mesh"); os.makedirs(O,exist_ok=True); os.makedirs(M,exist_ok=True); pack=sys.argv[1]=="pack"
for p in sorted(glob.glob((O if pack else M)+"/*.npz")):
    m=os.path.basename(p)
    if ".tmp" in m or (len(sys.argv)>2 and m[:-4] not in sys.argv[2:]): continue
    q=os.path.join(M if pack else O,m)
    if pack and os.path.exists(q) and os.path.getmtime(q)>os.path.getmtime(p): continue
    Z=np.load(p); A={}
    for k in Z.files:
        a=Z[k]; A[k]=(np.round(a*1000).astype("i4") if k.endswith(":v") else np.round(a*127).astype("i1") if k.endswith(":n") else a.astype("u2") if a.size and a.max()<65536 else a) if pack else (a.astype("f4")/1000 if k.endswith(":v") else a.astype("f4")/127 if k.endswith(":n") else a.astype("i4"))
    t=q+".tmp.npz"; (np.savez_compressed if pack else np.savez)(t,**A); os.replace(t,q); print(m,round(os.path.getsize(p)/1e6,1),"->",round(os.path.getsize(q)/1e6,1),"MB")
