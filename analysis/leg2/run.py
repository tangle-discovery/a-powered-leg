"""python analysis/leg2/run.py [names]     every sum the page may quote again, in order, on ONE frozen copy of the solids; then every --check; then headline.json
The owners go on building while this runs, so the solids are copied first, and only when they have stood still for a moment. It ends by saying whether the leg has moved since. About an hour with 4 processes, most of it full.py; FARM_CPUS sets them."""
import sys,os,shutil,subprocess,tempfile,time,hashlib,json
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(os.path.dirname(HERE)); ORDER=["mass","touch","toes","motor","touch_rule","drive","old_knee","hungry","lighter","full","headline"]; STUDIES="ankle lessheat guard heat evening needs margins onefan carries minutes inlet open_back knee_air sit calf_cover softguard guard_share frame_metal top_open spot gains frame_day endweight winback map".split()          # STUDIES: how the leg was chosen, on older solids and other air; kept with the commit they were made from, run only by name, not quoted
NEED=dict(kdrive="can upper end_cap slot_liner lamination coil trunnion_sleeve",adrive="housing end_cap slot_liner lamination coil trunnion_pin",frame="frame_left frame_right")          # heat.py reads areas and gaps off these and off the shells
CONDITION="computed for the leg with its knee top shut; nothing built, nothing measured"
CLOSED=("full","touch_rule")          # files whose numbers need the shut knee top
def commit():
    """the commit whose solids and records are reckoned: LEG_COMMIT where the folder is a copy without git; with a + when they have been changed since"""
    if os.environ.get("LEG_COMMIT"): return os.environ["LEG_COMMIT"]
    g=lambda *a:subprocess.run(["git",*a,"--","v2/out","v2/layout.py","order"],cwd=ROOT,capture_output=True,text=True).stdout.strip(); return g("log","-1","--format=%h")+("+" if g("status","--short") else "")
def stamp(n,of=None):
    """first lines of a file: the commit of the solids, and the condition its numbers stand on"""
    f=f"{HERE}/{n}.json"
    if os.path.exists(f): d=json.load(open(f)); [d.pop(k,None) for k in("solids_of_commit","condition")]; json.dump(dict(solids_of_commit=of or commit(),**(dict(condition=CONDITION) if n in CLOSED or n=="headline" else {}),**d),open(f,"w"),indent=1)
def state(d): return {f:hashlib.sha1(open(p,"rb").read()).hexdigest() for s in("out","mesh") for f in sorted(os.listdir(f"{d}/{s}")) for p in [f"{d}/{s}/{f}"] if f.endswith((".json",".npz"))}
def whole(d):
    """every kind in out/ has its mesh"""
    import numpy as np
    for f in os.listdir(d+"/out"):
        m=f[:-5]; z=set(np.load(f"{d}/mesh/{m}.npz").files) if os.path.exists(f"{d}/mesh/{m}.npz") else set(); lost=[p["id"] for p in json.load(open(f"{d}/out/{f}"))["parts"] if p["id"]+":f" not in z]
        if [x for x in lost if x in NEED.get(m,"").split() or x.startswith("shell_")]: return f"{m}: no mesh for {', '.join(lost[:4])}"          # areas and gaps are read off these
        if lost: print(f"note: {m} has no mesh yet for {', '.join(lost[:4])}{' and more' if len(lost)>4 else ''}: weight right, centre taken at its place",flush=True)
    return ""
def freeze(to):
    for _ in range(40):
        why=""
        try:
            a=state(ROOT+"/v2"); [shutil.copytree(f"{ROOT}/v2/{s}",f"{to}/{s}",dirs_exist_ok=True) for s in("out","mesh")]; time.sleep(3); why="still being written" if state(to)!=a or state(ROOT+"/v2")!=a else whole(to)
        except Exception as e: why=type(e).__name__
        if not why: return a
        print("waiting for the solids:",why,flush=True); time.sleep(10)
    sys.exit("the solids never stood still")
if __name__=="__main__":
    names=[n for n in (STUDIES+ORDER if sys.argv[1:] else ORDER) if not sys.argv[1:] or n in sys.argv[1:]]; bad=[]
    with tempfile.TemporaryDirectory() as t:
        a=freeze(t); C_=commit(); env=dict(os.environ,LEG_SOLIDS=t); call=lambda *x:subprocess.run([sys.executable,*x],env=env,cwd=ROOT).returncode
        for n in names:
            s=time.time(); print(f"\n== {n}",flush=True)
            if call(f"{HERE}/{n}.py"): bad.append(n+" broke")
            stamp(n,C_); print(f"({time.time()-s:.0f} s)",flush=True)
        for n in names:
            print(f"\n== {n} --check",flush=True)
            if call(f"{HERE}/{n}.py","--check"): bad.append(n+" --check")
        try: moved=[f for f,h in state(ROOT+"/v2").items() if a.get(f)!=h]
        except OSError: moved=["files in work"]
    print("\nall of one leg: every check passes" if not bad else "\nFAILED: "+", ".join(bad)); print("the solids have not moved since" if not moved else "moved since the copy: "+", ".join(moved)); sys.exit(bool(bad))
