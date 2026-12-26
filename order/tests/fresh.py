"""Were the packed solids drawn from the sources they were committed with, or do they hold old shapes out of a drawer?
python order/tests/fresh.py pack FOLDER [commit ..]     writes what the other half needs: the scripts' history as one small file, the packed meshes as links into the store
python fresh.py draw FOLDER [-j 16]                     on the farm: draws and compares; FOLDER/said.txt
python fresh.py look FOLDER loom:3740dbd knee:3850140 ..     what a difference is: the packed kind and the fresh one taken from each other (mm3 on either side: nothing means the same solid with other triangles),
                                                        and the section drawn twice more with its neighbours moved by up to 0.0005 mm, less than packing rounds: what differs then, too, is the way finder's chance and no old shape
For each section that keeps shapes, and each packed state of it that was in force at one of the commits asked for (default: now, the last proof, the last sums):
  then    the scripts of the commit that packed it, drawn in an empty home, against the packed solids. A difference: the packed shape does not come from the sources beside it
  search  for each such kind: the newest earlier commit whose scripts do give the packed shape, and the first later one that no longer does: old since then
  now     today's scripts, once with kit.py before c8336e7 (countersunk screws) and once as it is: what the screws change, and what else
How much: volume, outer measures, and the greatest distance from a corner of one mesh to the nearest corner of the other. Neighbours are the packed ones of the same commit; that a neighbour lay unpacked in another state is not seen."""
import os,sys,json,io,subprocess,tarfile,hashlib,shutil,time,argparse
from concurrent.futures import ThreadPoolExecutor
import numpy as np
SEC="knee ankle battery covers loom".split(); MOD="socket knee kdrive adrive spring foot battery boards frame ankle covers loom".split(); SCREW="c8336e7"
def pack(F,asked):
    R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); S=os.path.expanduser("~/v2/farm/store"); g=lambda *a:subprocess.run(["git","-C",R,*a],capture_output=True,check=True).stdout; gs=lambda *a:g(*a).decode().split("\n")[:-1]
    os.makedirs(F+"/blob"); pre=gs("rev-parse","--short=7",SCREW+"^")[0]; asked=asked or ["HEAD",json.load(open(R+"/order/proof.json"))["commit"],json.load(open(R+"/analysis/leg2/mass.json"))["solids_of_commit"]]; asked=[gs("rev-parse","--short=7",a)[0] for a in asked]
    cases={}
    for m in SEC:
        for a in asked: c=gs("log","-1","--format=%h","--abbrev=7",a,"--",f"v2/mesh/{m}.npz")[0]; cases.setdefault(f"{m} {c}",[]).append(a)
    H={m:gs("log","--format=%h","--abbrev=7","--",f"v2/{m}.py",*(f"v2/{q}.py" for q in "kit layout skinfix flat loom_route loom_thigh loom_ends battery_fit".split()),"v2/battery_ways.json","v2/loom_coil.json","v2/ports-boards.json") for m in SEC}
    need={asked[0],pre,*(k.split()[1] for k in cases),*(c for h in H.values() for c in h)}; tree={}; text={}; mesh=set(); at={c for k in cases for c in[k.split()[1]]}|{asked[0]}
    for c in need:
        T={}
        for l in gs("ls-tree","-r",c,"v2","analysis/leg2"):
            q,f=l.split("\t"); s=q.split()[2]; d=os.path.dirname(f)
            if f.endswith(".npz") and d=="v2/mesh": 
                if c in at: T[f]=s; mesh.add(s)
            elif d in("v2","v2/out","v2/n1") and f.endswith((".py",".json")) or d=="analysis/leg2" and f.endswith(".py"): T[f]=s; text[s]=1
        tree[c]=T
    p=subprocess.run(["git","-C",R,"cat-file","--batch"],input="\n".join(text).encode()+b"\n",capture_output=True).stdout; i=0
    with tarfile.open(F+"/text.tar.xz","w:xz") as t:
        while i<len(p):
            e=p.index(b"\n",i); s,_,n=p[i:e].decode().split(); n=int(n); k=tarfile.TarInfo(s); k.size=n; t.addfile(k,io.BytesIO(p[e+1:e+1+n])); i=e+2+n
    for s in mesh:
        b=g("cat-file","blob",s); h=hashlib.sha256(b).hexdigest(); q=f"{S}/{h[:2]}/{h}"
        if not os.path.exists(q): os.makedirs(os.path.dirname(q),exist_ok=True); open(q+".t","wb").write(b); os.replace(q+".t",q); print("new in the store:",len(b)//1000,"kB")
        os.link(q,f"{F}/blob/{s}")
    json.dump(dict(cases=cases,history=H,tree=tree,head=asked[0],pre=pre,order={c:i for i,c in enumerate(gs("log","--format=%h","--abbrev=7"))},when={c:gs("log","-1","--format=%cd %s","--date=format:%d %B %H:%M",c)[0][:100] for c in need}),open(F+"/plan.json","w")); shutil.copy(os.path.abspath(__file__),F); print(len(cases),"packed states,",len(need),"commits,",os.path.getsize(F+"/text.tar.xz")//1000,"kB of scripts,",len(mesh),"meshes")
def draw(F,j,look=None):
    P=json.load(open(F+"/plan.json")); D=P["tree"]; W=F+"/work"; T=F+"/text"; [shutil.rmtree(q,ignore_errors=True) for q in(W,T)]; os.makedirs(W); os.makedirs(T); tarfile.open(F+"/text.tar.xz").extractall(T,filter="data"); out=open(F+("/look.txt" if look else "/said.txt"),"w"); n=[0]
    def say(*x): t=" ".join(map(str,x)); print(t,flush=True); out.write(t+"\n"); out.flush()
    blob=lambda s:f"{T}/{s}" if os.path.exists(f"{T}/{s}") else f"{F}/blob/{s}"
    def solids(js,z):
        K={}
        for p in json.load(open(js))["parts"]: i=p["id"]; v=z[i+":v"] if i+":v" in z.files else None; K[i]=(p["vol_mm3"],v/1000. if v is not None and v.dtype.kind=="i" else v,np.array(p["T"],float),z[i+":f"].astype(int) if v is not None else None)
        return K
    def packed(m,c): return solids(blob(D[c][f"v2/out/{m}.json"]),np.load(blob(D[c][f"v2/mesh/{m}.npz"])))
    def fresh(m,c,near,kit=None,shake=0):
        """the scripts of commit c in an empty home; neighbours packed at commit near; kit.py of another commit"""
        n[0]+=1; w=f"{W}/{m}-{c}-{n[0]}-{os.urandom(3).hex()}"; o=w+"/home/v2/out"; os.makedirs(o); t=dict(D[c]); near!=c and t.update({f:s for f,s in D[near].items() if f.startswith("v2/mesh/") or f.startswith("v2/out/") and not f.endswith(f"/{m}.json")})
        if kit: t["v2/kit.py"]=D[kit]["v2/kit.py"]
        for f,s in t.items(): os.makedirs(os.path.dirname(f"{w}/tree/{f}"),exist_ok=True); shutil.copy(blob(s),f"{w}/tree/{f}")
        os.makedirs(w+"/tree/order",exist_ok=True); e=dict(os.environ,HOME=w+"/home",SLOT_HELD="1",PYTHONDONTWRITEBYTECODE="1",OMP_NUM_THREADS="1"); [e.pop(k,None) for k in("V2_OUT","V2_KEEP")]
        for q in MOD:
            f=f"{w}/tree/v2/mesh/{q}.npz"
            if q!=m and os.path.exists(f): Z=np.load(f); rng=np.random.default_rng(shake); np.savez(f"{o}/{q}.npz",**{k:(Z[k].astype("f4")/1000 if k.endswith(":v") else Z[k].astype("f4")/127 if k.endswith(":n") else Z[k].astype("i4")) if Z[k].dtype.kind in "iu" else Z[k] for k in Z.files} if not shake else {k:((lambda V:(lambda U,n:(U+rng.uniform(-5e-4,5e-4,U.shape))[n.reshape(-1)].astype("f4"))(*np.unique(V,axis=0,return_inverse=True)))(Z[k].astype("f8")/1000) if k.endswith(":v") and Z[k].dtype.kind=="i" else Z[k].astype("f4")/127 if k.endswith(":n") and Z[k].dtype.kind=="i" else Z[k].astype("i4") if Z[k].dtype.kind in "iu" else Z[k]) for k in Z.files})
        with open(w+".log","w") as log:
            try: r=subprocess.run([sys.executable,"-u",f"v2/{m}.py"],cwd=w+"/tree",env=e,stdout=log,stderr=log,timeout=2400).returncode
            except subprocess.TimeoutExpired: r="late"
        K=None
        if os.path.exists(f"{o}/{m}.npz"):
            K=solids(f"{w}/tree/v2/out/{m}.json",np.load(f"{o}/{m}.npz"))
        shutil.rmtree(w); tail=[l for l in open(w+".log",errors="replace").read().split("\n") if l.strip()][-1:]
        return K,(f"code {r}: {tail[0][:200] if tail else ''}" if r else "")
    def much(a,b):
        """'' if the two are the same, else how much they differ"""
        if a is None: return "not in the first"
        if b is None: return "not in the second"
        d=[]
        if a[2].shape!=b[2].shape: d.append(f"pieces {len(a[2])} -> {len(b[2])}")
        elif abs(a[2]-b[2]).max()>2e-3: q=np.abs(a[2].reshape(-1,3,4)-b[2].reshape(-1,3,4)); d.append(f"place moved by up to {q[:,:,3].max():.3f} mm"+(f", turned ({q[:,:,:3].max():.4f})" if q[:,:,:3].max()>1e-4 else ""))
        if abs(a[0]-b[0])>.011+1e-6*abs(b[0]): d.append(f"volume {a[0]:g} -> {b[0]:g} mm3 ({100*(b[0]/a[0]-1) if a[0] else 0:+.2f} %)")
        x,y=a[1],b[1]
        if (x is None)!=(y is None): d.append("mesh missing on one side")
        elif x is not None and (x.shape!=y.shape or abs(x-y).max()>2e-3):
            from scipy.spatial import cKDTree as KD
            s=max(abs(x.min(0)-y.min(0)).max(),abs(x.max(0)-y.max(0)).max()); h=max(KD(x).query(y)[0].max(),KD(y).query(x)[0].max())
            if h>2e-3 or s>2e-3: d.append(f"outer measures {s:.3f} mm, corners up to {h:.3f} mm apart")
        return "; ".join(d)
    def diff(a,b): return {i:t for i in sorted(set(a)|set(b)) for t in[much(a.get(i),b.get(i))] if t}
    X=ThreadPoolExecutor(j); Y=ThreadPoolExecutor(64); bad=[0]
    def then(k,asked):
        m,c=k.split(); S=[]; A,B=(X.submit(fresh,m,c,c) for _ in(0,1)); (a,ea),(b,_)=A.result(),B.result(); pk=packed(m,c); head=f"== {m}, packed at {c} ({P['when'][c]}), in force at {', '.join(asked)}"
        if a is None: bad[0]+=1; return [head,f"   NO ANSWER: its own scripts do not draw it now: {ea}"]
        luck=diff(a,b) if b else {}; d={i:t for i,t in diff(pk,a).items() if i not in luck}; S.append(head+(f" [{ea}]" if ea else "")); luck and S.append(f"   comes out different by itself, not judged: {', '.join(luck)}")
        if not d: return S+[f"   all {len(pk)-len(luck)} kinds are what their own scripts give"]
        bad[0]+=1; S.append(f"   {len(d)} of {len(pk)} kinds are NOT what the scripts committed with them give (packed -> drawn fresh):"); h=P["history"][m]; full=[q for q in h if q in P["tree"]]
        i=next((x for x,q in enumerate(full) if q==c),None); older=full[i+1:] if i is not None else [q for q in full if P["order"].get(q,0)>P["order"].get(c,0)]; older=older[:24]; R=list(X.map(lambda q:(q,fresh(m,q,c)[0]),older))
        for i,t in d.items():
            hit=next((x for x,(q,K) in enumerate(R) if K and i in pk and i in K and not much(pk[i],K[i])),None)
            S.append(f"      {m}/{i}: {t}. "+(f"No commit searched ({len(older)} back) gives the packed shape: drawn from files between commits, or with other neighbours" if hit is None else f"The packed shape is that of {R[hit][0]} ({P['when'][R[hit][0]]}); old since {R[hit-1][0] if hit else c} ({P['when'][R[hit-1][0] if hit else c]})"))
        return S
    def now(m):
        c=P["head"]; A,B=X.submit(fresh,m,c,c,P["pre"]),X.submit(fresh,m,c,c); (a,ea),(b,eb)=A.result(),B.result(); S=[f"== {m}, today's scripts ({c}) against the solids packed now"]
        if a is None or b is None: bad[0]+=1; return S+[f"   NO ANSWER: {ea} {eb}"]
        pk=packed(m,c); sc=diff(a,b); d=diff(pk,a); S.append(f"   countersunk screws (c8336e7): {len(sc)} kinds"+(": "+", ".join(sc) if sc else "")); S.append(f"   anything else: {len(d)} kinds"); return S+[f"      {m}/{i}: {t}" for i,t in d.items()]
    def apart(a,b):
        """mm3 that only the one has, and only the other"""
        import manifold3d as m3
        def man(k):
            for d in(4,3,2):
                U,q=np.unique(k[1].astype(float).round(d),axis=0,return_inverse=True); f=q.reshape(-1)[k[3]]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; x=m3.Mesh(U.astype("f4"),f.astype("u4")); x.merge(); m=m3.Manifold(x)
                if m.status()==m3.Error.NoError: return m
        x,y=man(a),man(b); return "mesh not closed" if x is None or y is None else f"only packed {(x-y).volume():.2f} mm3, only fresh {(y-x).volume():.2f} mm3, of {x.volume():.0f}"
    if look:
        def one(k):
            m,c=k.split(":"); (a,ea),(b,_),(d,_)=[q.result() for q in[X.submit(fresh,m,c,c,None,s_) for s_ in(0,1,2)]]; S=[f"== {m} at {c}"]
            if a is None: return S+[f"   NO ANSWER: {ea}"]
            pk=packed(m,c); D_=diff(pk,a); ch={}
            for q in(b,d): q and ch.update(diff(a,q))
            S.append(f"   packed and fresh differ in {len(D_)} kinds; with neighbours shaken by 0.0005 mm {len(ch)} kinds come out different; {len(set(D_)-set(ch))} of the {len(D_)} are not among these")
            for i,t in D_.items(): S.append(f"      {m}/{i}: {t} | {apart(pk[i],a[i]) if i in pk and i in a and pk[i][1] is not None and a[i][1] is not None else ''} | shaken: {ch.get(i,'no change')}")
            return S
        for q in[Y.submit(one,k) for k in look]: [say(l) for l in q.result()]
        return 0
    J=[Y.submit(then,k,a) for k,a in P["cases"].items()]+[Y.submit(now,m) for m in SEC]
    for q in J:
        try: [say(l) for l in q.result()]
        except Exception as e: bad[0]+=1; say("NO ANSWER:",type(e).__name__,str(e)[:300])
    say(f"{n[0]} drawings; {bad[0]} packed states or sections with a difference or without an answer" if bad[0] else f"{n[0]} drawings; every packed state is what its own scripts give"); return bad[0]>0
if __name__=="__main__":
    if not os.environ.get("FARM_CPUS"): sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+"/../../v2"); import slot; HELD=slot.slot("check"); HELD.__enter__()      # one heavy job at a time on a shared computer
    if sys.argv[1]=="pack": pack(os.path.abspath(sys.argv[2]),sys.argv[3:])
    elif sys.argv[1]=="look": sys.exit(draw(os.path.abspath(sys.argv[2]),24,sys.argv[3:]))
    else: sys.exit(draw(os.path.abspath(sys.argv[2]),int(sys.argv[sys.argv.index("-j")+1]) if "-j" in sys.argv else 16))
