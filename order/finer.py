"""Draws chosen kinds again with a much finer mesh, from the same scripts that drew the leg, and touches nothing of theirs: it works in a copy.
  python order/finer.py OUTDIR MESHDIR module/kind ..      -> OUTDIR/<module>.npz with id:v, id:f of those kinds and id:e, their chord error, and id:cv, id:cf, the same kind as coarse as it always was, and OUTDIR/<module>.txt, what the script said
  python order/finer.py --store module/kind ..           once, after a drawing: the same into finer/ beside ~/v2/out and in v2/mesh, where order/prove.py finds them and need not draw; a stored one that no longer fits its ordinary mesh is not used
Chord error an eighth, angle a fifth of what the script asks for. For order/prove.py, which looks again at light rubs with them.
Each script runs with an empty home folder, so nothing it kept from an earlier, coarser run is used."""
import sys,os,ast,subprocess,shutil,tempfile,runpy
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
def beside(root,M):
    """the scripts of analysis/leg2 that v2/M.py takes in, directly or through another: a drawing somewhere else needs them beside it"""
    out=[]; left=[M]; seen=set()
    while left:
        n=left.pop(); f=next((q for q in(f"v2/{n}.py",f"analysis/leg2/{n}.py") if os.path.exists(f"{root}/{q}")),None)
        if f is None or n in seen: continue
        seen.add(n); out+=[f]*f.startswith("analysis/")
        for x in ast.walk(ast.parse(open(f"{root}/{f}").read())): left+=[a.name for a in x.names] if isinstance(x,ast.Import) else [x.module] if isinstance(x,ast.ImportFrom) and x.module else []
    return sorted(out)
def one(M,ids):
    """in the copy: runs v2/M.py with a finer mesher for the kinds ids"""
    v=os.getcwd(); sys.path.insert(0,v); import kit
    mesh,add,on=kit.mesh,kit.Kit.add,[None]; E={}; A={}
    def finer(shape,tol,ang):
        if not on[0]: return mesh(shape,tol,ang)
        i=on[0]; A[i+":cv"],_,A[i+":cf"]=mesh(shape,tol,ang)             # first as fine as ever: prove.py wants to find there exactly the mesh it knows, or the drawing has changed
        E[i]=max(tol/8,.0015); return mesh(shape,E[i],ang/5)
    def add2(s,id,*a,**k):
        on[0]=id if id in ids else None
        try: return add(s,id,*a,**k)
        finally: on[0]=None
    kit.mesh=finer; kit.Kit.add=add2; sys.argv=[M+".py"]; 
    try: runpy.run_path(f"{v}/{M}.py",run_name="__main__")
    finally: import numpy as np; np.savez(f"{v}/finer-{M}.npz",**A,**{i+":e":np.array(x) for i,x in E.items()})
def make(out,meshes,kinds,limit=1500,scripts=None):
    import numpy as np
    by={}; [by.setdefault(k.split("/",1)[0],[]).append(k.split("/",1)[1]) for k in kinds]; os.makedirs(out,exist_ok=True); W=tempfile.mkdtemp(prefix="finer-"); P={}; got=[]; drawn=lambda M:os.stat(f"{W}/{M}/mesh/{M}.npz"); was={}
    for M in by:
        d=f"{W}/{M}"; shutil.copytree(scripts or ROOT+"/v2",d+"/v2",ignore=shutil.ignore_patterns("mesh","field","__pycache__")); os.makedirs(d+"/home"); shutil.copytree(meshes,d+"/mesh"); was[M]=(drawn(M).st_mtime_ns,drawn(M).st_ino); [(os.makedirs(os.path.dirname(f"{d}/{q}"),exist_ok=True),shutil.copy(f"{ROOT}/{q}",f"{d}/{q}")) for q in beside(ROOT,M)]; env=dict(os.environ,HOME=d+"/home",V2_OUT=d+"/mesh",PYTHONDONTWRITEBYTECODE="1",NUMBA_CACHE_DIR=d+"/home")
        P[M]=subprocess.Popen([sys.executable,os.path.abspath(__file__),"--one",M,*by[M]],cwd=d+"/v2",env=env,stdout=open(f"{out}/{M}.txt","w"),stderr=subprocess.STDOUT)
    for M,p in P.items():
        try: p.wait(limit)
        except subprocess.TimeoutExpired: p.kill(); p.wait(); open(f"{out}/{M}.txt","a").write(f"\nstopped after {limit} s\n")
        f=f"{W}/{M}/mesh/{M}.npz"                                         # sizes.check may complain after the meshes are written; only the shapes count, and prove.py compares them with the list
        if (drawn(M).st_mtime_ns,drawn(M).st_ino)!=was[M]:                # written again; it may be the same to the byte, if none of the kinds asked for is meshed by kit.py
            Z=np.load(f); e=f"{W}/{M}/v2/finer-{M}.npz"; E=dict(np.load(e)) if os.path.exists(e) else {}; np.savez(f"{out}/{M}.npz",**{f"{i}:{q}":Z[f"{i}:{q}"] for i in by[M] for q in "vf" if f"{i}:v" in Z},**E); got.append(M)
    shutil.rmtree(W,ignore_errors=True); return got
if __name__=="__main__":
    if sys.argv[1]=="--one": one(sys.argv[2],set(sys.argv[3:]))
    elif sys.argv[1]=="--store":
        d=os.path.expanduser(os.environ.get("V2_OUT","~/v2/out")); t=tempfile.mkdtemp(prefix="store-"); want=sys.argv[2:]; got=make(t,d,want,limit=7200); import numpy as np
        for M in got:
            Z=dict(np.load(f"{t}/{M}.npz")); no=[k for k in want if k.startswith(M+"/") and k.split("/",1)[1]+":e" not in Z]
            for o in(d,ROOT+"/v2/mesh"):
                os.makedirs(o+"/finer",exist_ok=True); f=f"{o}/finer/{M}.npz"; old=dict(np.load(f)) if os.path.exists(f) else {}; np.savez_compressed(f,**{**old,**Z})
            print(f"{M}: stored"+(f"; not finer: {', '.join(no)}" if no else ""))
        for M in sorted({k.split('/')[0] for k in want}-set(got)): print(f"{M}: drew nothing:",open(f"{t}/{M}.txt").read()[-300:])
        shutil.rmtree(t,ignore_errors=True)
    else: print("drawn again:",make(sys.argv[1],sys.argv[2],sys.argv[3:]))
