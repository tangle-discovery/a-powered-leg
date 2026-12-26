"""V2_OUT names the folder of the solids in meshes, check, quick, sec and peek; without it they use ~/v2/out as before.   python order/tests/test_out.py [--old FOLDER]
Two small sections of made-up boxes are laid once in <home>/v2/out and once elsewhere, with an empty home. Each script must give the same answer both ways, and must not make or read <home>/v2/out when V2_OUT is set.
--old: a folder with earlier copies of the scripts; the answers without V2_OUT must be the same as theirs."""
import os,sys,json,shutil,subprocess,tempfile,re
import numpy as np
if not os.environ.get("FARM_CPUS"): sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+"/../../v2"); import slot; HELD=slot.slot("check"); HELD.__enter__()      # one heavy job at a time on a shared computer
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OLD=sys.argv[sys.argv.index("--old")+1] if "--old" in sys.argv else None; T=tempfile.mkdtemp(); bad=0; n=0
V=np.array([[x,y,z] for x in(0,1) for y in(0,1) for z in(0,1)],float); F=np.array([[0,1,3],[0,3,2],[4,6,7],[4,7,5],[0,4,5],[0,5,1],[2,3,7],[2,7,6],[0,2,6],[0,6,4],[1,5,7],[1,7,3]],"i4"); I=[1,0,0,0,0,1,0,0,0,0,1,0]
def box(lo,hi): v=V*(np.array(hi)-lo)+lo; return v.astype("f4"),((V-.5)/3**.5*2).astype("f4"),F
def lay(home,out,src):
    """a tree with the scripts of src, and the boxes in out"""
    t=home+"/tree/v2"; os.makedirs(t+"/out"); os.makedirs(t+"/mesh"); os.makedirs(out)
    for f in os.listdir(R+"/v2"): f.endswith(".py") and shutil.copy(f"{R}/v2/{f}",t)
    if src: [shutil.copy(f"{src}/{f}",t) for f in os.listdir(src)]
    for m,P in dict(knee=[("block",[-20,-20,480],[20,20,520]),("rod",[-5,-5,515],[5,5,560])],foot=[("sole",[-30,-20,500],[30,20,510])]).items():
        A={}; K=[]
        for i,a,b in P: v,nn,f=box(a,b); A.update({i+":v":v,i+":n":nn,i+":f":f}); K.append(dict(id=i,name=i,mat="steel",group="shank",T=[I],solids=1,vol_mm3=float(np.prod(np.array(b)-a))))
        np.savez(f"{out}/{m}.npz",**A); json.dump(dict(module=m,parts=K),open(f"{t}/out/{m}.json","w"))
    return home+"/tree"
def run(tree,home,out,cmd):
    e={k:v for k,v in os.environ.items() if k not in("V2_OUT","V2_JS")}; e.update(HOME=home,SLOT_HELD="1",PYTHONDONTWRITEBYTECODE="1"); out and e.update(V2_OUT=out)
    r=subprocess.run(cmd,cwd=tree,env=e,capture_output=True,text=True,timeout=300); s=(r.stdout+r.stderr).replace(home,"HOME").replace(out or "\0","OUT"); return r.returncode,re.sub(r"\b\d+(\.\d+)? ?s\b|Time: .*|Saved: .*|Fra:.*\n","-" if cmd[0]!="blender" else "",s)      # Blender counts its memory and seconds aloud
JOBS=[("meshes",["python","v2/meshes.py","pack"],["v2/mesh/knee.npz","v2/mesh/foot.npz"]),("check",["python","v2/check.py"],[]),("quick",["python","v2/quick.py","q.png","side","0,0,510,90","no","knee","foot"],["q.png"]),("sec",["python","v2/sec.py","s.png","y","0","-60","60","-200","600","1","knee","foot"],["s.png"])]
if shutil.which("blender") and "--no-blender" not in sys.argv: JOBS.append(("peek",["blender","-b","-P","v2/peek.py","--","knee,foot","p.png","quarter","0,0,510,120"],["p.png"]))
def same(a,b):
    if a.endswith(".npz"): x,y=np.load(a),np.load(b); return x.files==y.files and all(np.array_equal(x[k],y[k]) for k in x.files)
    from PIL import Image; x,y=(np.asarray(Image.open(q)).astype(int) for q in(a,b)); return x.shape==y.shape and abs(x-y).max()<=2
def say(ok,t):
    global bad,n; n+=1; bad+=not ok; print("ok  " if ok else "WRONG",t)
H1,H2,H3=(T+q for q in("/a","/b","/c")); t1=lay(H1,H1+"/v2/out",None); t2=lay(H2,T+"/elsewhere",None); t3=lay(H3,H3+"/v2/out",OLD) if OLD else None
for name,cmd,files in JOBS:
    a=run(t1,H1,None,cmd); b=run(t2,H2,T+"/elsewhere",cmd); there=all(os.path.exists(f"{t}/{f}") for t in(t1,t2) for f in files); say(a==b and there and all(same(f"{t1}/{f}",f"{t2}/{f}") for f in files),f"{name}: the same answer from ~/v2/out and from $V2_OUT (code {a[0]}, {len(a[1])} letters, {len(files)} files)"); a==b or print(a,b)
    say(not os.path.exists(H2+"/v2/out"),f"{name}: ~/v2/out is left alone when V2_OUT is set")
    if OLD: c=run(t3,H3,None,cmd); say(a==c and there and all(same(f"{t1}/{f}",f"{t3}/{f}") for f in files),f"{name}: without V2_OUT the same as the earlier script"); a==c or print(a,c)
os.remove(H1+"/v2/out/foot.npz"); os.makedirs(H1+"/x",exist_ok=True); r=run(t1,H1,None,["python","v2/meshes.py","unpack"]); say(r[0]==0 and os.path.exists(H1+"/v2/out/foot.npz"),"meshes unpack: writes to ~/v2/out"); r=run(t1,H1,H1+"/x",["python","v2/meshes.py","unpack"]); say(r[0]==0 and sorted(os.listdir(H1+"/x"))==["foot.npz","knee.npz"],"meshes unpack: writes to $V2_OUT")
shutil.rmtree(T); print(f"{n} cases, {bad} wrong"); sys.exit(bad>0)
