"""The work behind ./rebuild.sh, whose first lines say what it does. Steps run in the order of their needs; one that fails does not stop those that do not need it."""
import sys,os,json,subprocess,time,argparse,shutil,signal,collections,io
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); SRC=os.path.dirname(HERE)
SOLIDS="socket knee kdrive adrive spring foot battery boards frame ankle covers loom".split()
# what a drawing script reads of its neighbours: found by reading the scripts, and checked by the list of files each one opened
# Made by the scripts of v2/ and committed. All of them are taken out of the clone before the first step, so nothing can lean on an earlier build.
# A step that asks for one of them before this run has made it is FAILED, also when the script itself went on without it.
PRODUCTS=[*(f"v2/out/{m}.json" for m in SOLIDS),*(f"v2/mesh/{m}.npz" for m in SOLIDS),*("v2/"+q for q in "ports-boards.json drawn-boards.json battery_ways.json leaves.json vents.json loom_ways.json loom_bend.json loom_trapped.json".split()),"order/loom.json","order/mistakes-loom.json","parts.csv","analysis/leg2/mass.json"]
MADE_BY={**{m:[f"v2/out/{m}.json",f"v2/mesh/{m}.npz"] for m in SOLIDS},"cables":["v2/loom_bend.json","v2/loom_trapped.json"],"record":["order/loom.json","order/mistakes-loom.json"],"parts":["parts.csv"],"weights":["analysis/leg2/mass.json"]}
for _m,_f in dict(boards=["v2/ports-boards.json","v2/drawn-boards.json"],battery=["v2/battery_ways.json"],covers=["v2/leaves.json","v2/vents.json"],loom=["v2/loom_ways.json"]).items(): MADE_BY[_m]+=_f
NEEDS=dict(frame=["boards"],ankle=["frame"],covers=["frame"],loom=["socket","knee","kdrive","adrive","spring","ankle","battery","boards","frame","covers"])
PACK="import sys; sys.argv=['meshes.py','pack',*sys.argv[1:]]; exec(compile(open('v2/meshes.py').read(),'v2/meshes.py','exec'),dict(__file__='v2/meshes.py',__name__='__main__'))"
def steps():
    S=collections.OrderedDict(); add=lambda n,what,cmd,needs=(),limit=1800,long=False: S.__setitem__(n,dict(what=what,cmd=cmd,needs=list(needs),limit=limit,long=long))
    draw={"battery":[["env","STAGE=1","python","-u","v2/battery.py"],["python","-u","v2/battery_route.py"],["python","-u","v2/battery.py"]]}      # its wires: first as asked for, then pushed clear, then drawn
    for m in SOLIDS: add(m,f"solids of {m}, and packed",[*draw.get(m,[["python","-u",f"v2/{m}.py"]]),["python","-c",PACK,m]],NEEDS.get(m,[]),7200)
    add("cables","the loom's cables: bent, trapped",[["python","v2/loom_bend.py"],["python","v2/loom_trapped.py"]],["loom"],7200)
    add("record","the loom's record from its solids",[["python","v2/loom_record.py"]],["loom","cables"])
    add("parts","parts.csv: every kind with material, maker, mass, source",[["python","making/parts.py"]],SOLIDS+["record"])
    add("weights","weight, centre and inertia of every kind",[["python","analysis/leg2/mass.py"],["python","analysis/leg2/mass.py","--check"]],SOLIDS+["record"])
    add("order","every piece once, the finished leg equals the solids; no sweeps",[["python","making/rebuild.py","--read-order"]],SOLIDS+["record"])
    add("circuits","the boards' circuits checked, their diagrams drawn",[["python","v2/circuit.py"]],["boards"])
    add("nets","circuits closed on the solids, no short",[["python","order/nets.py","--gate"]],SOLIDS)
    add("rooms","covers and loom keep to the numbers agreed between them",[["python","making/rooms.py"]],["covers","loom"])
    add("walker","the leg's numbers for the walker",[["node","walker/mkleg.mjs"],["node","walker/test.mjs"]],["weights"])
    add("page","the page, ways nobody has worked out left open",[["node","page/build.mjs","--have","-j","2"]],SOLIDS+["record"],3600)
    add("pagetest","the page's own tests, in a browser",[["npm","--prefix","page","test"]],["page"],3600)
    add("checks","check.sh",[["./check.sh"]],(),6000)
    add("private","no key, address, account folder or strange author in the files or the history",[["python","making/private.py"]],[n for n in S],3600)
    add("proof","every way swept, there and back; the bend; loose pieces",[["python","-u","making/rebuild.py","--proof"]],SOLIDS+["record"],14400,True)
    add("sums","strength, drives, heat, evening: analysis/leg2",[["python","analysis/leg2/run.py"]],SOLIDS,14400,True)
    add("pictures","the four pictures, draft size",[["renders/make.sh","draft"]],SOLIDS,14400,True)
    return S
# made by hand or by runs that take a farm; never made again here. (what, files, how it is made)
STORED=[("pictures",["renders/pictures.json","renders/hero.jpg","renders/leg.jpg","renders/open.jpg","renders/apart.jpg"],"renders/make.sh, renders/farm.sh","pictures"),("proof of the order",["order/proof.json"],"order/farm.sh --apart --committed, then --record","proof"),
("sums of strength, drives, heat and evening",["analysis/leg2/headline.json"],"analysis/leg2/chain.sh COMMIT, on the farm","sums"),("air: flow and heat solved",["analysis/air/result.json","analysis/air"],"analysis/leg2/chain.sh COMMIT, on the farm",None),
("the way of every wire, the coil at the knee, where plugs wait: found once by a search whose next answer would be another, so the judged one is kept",["v2/loom_lines.json","v2/loom_coil.json","v2/loom_wait.json"],"v2/loom.py --find, v2/loom_coil.py, v2/loom_wait.py",None),
("ways on the page",["page/ways/answers.json.gz"],"page/build/ways.sh, on the farm",None),("the page's workshop",["page/room"],"page/build/room.sh, on the farm",None),("the person",["person/person.glb"],"person/person.py; its sources, 700 MB, are not in the repository (person/fetch.sh)",None),
("the walker's networks",["walker/src/nets.js"],"walker/train, on the farm",None),("the measured walk of people",["walker/src/gaitdata.js"],"walker/mkgait.py",None),
("how the loom's cables bend, warm up and wear",["v2/loom_roll.json","v2/loom_heat.json","v2/loom_life.json","v2/loom_moving.json","v2/loom_ring.json"],"v2/loom_roll.py and its fellows, hours",None),("closed shape of the drives' gaiter",["analysis/leg2/gaiter_shapes.npz"],"analysis/leg2/gaiter.py",None)]
HOOK='''import os,sys
_L=os.environ.get("REBUILD_OPENED")
if _L:
    _r=[f(q) for q in os.environ["REBUILD_INSIDE"].split(":") for f in(os.path.realpath,os.path.abspath)]; _h=os.environ.get("HOME","?"); _s=set(); _fd=os.open(_L,os.O_WRONLY|os.O_APPEND|os.O_CREAT); _st=os.stat; _me=os.path.basename(sys.argv[0]) if getattr(sys,"argv",None) else "?"
    _p=set(os.environ.get("REBUILD_PRODUCTS","").split(":"))-{""}
    def _say(k,p):
        try:
            if isinstance(p,int): return
            p=os.path.abspath(os.fsdecode(p)); t=(k,p)
            if p in _p and k in("read","look"):
                try: _st(p)
                except FileNotFoundError: os.write(_fd,f"early-{k}\\t{os.path.basename(sys.argv[0]) if getattr(sys,'argv',None) else '?'}\\t{p}\\n".encode())
                return
            if t in _s or p.startswith(("/proc","/dev","/sys")): return
            _s.add(t)
            if any(p==q or p.startswith(q+"/") for q in _r): return
            os.write(_fd,f"{k}\\t{os.path.basename(sys.argv[0]) if getattr(sys,'argv',None) else '?'}\\t{p}\\n".encode())
        except Exception: pass
    def _hook(e,a):
        if e=="open" and a: _say("write" if len(a)>1 and isinstance(a[1],str) and a[1][:1] in "wax" else "read",a[0])
        elif e in("os.listdir","os.scandir") and a and a[0] is not None: _say("list",a[0])
    _b={os.path.basename(q) for q in _p}; sys.addaudithook(_hook)
    def stat(p,*a,**k):
        if isinstance(p,str) and (p.startswith(_h) or os.path.basename(p) in _b): _say("look",p)
        return _st(p,*a,**k)
    [q.add(stat) for q in(os.supports_dir_fd,os.supports_fd,os.supports_follow_symlinks) if _st in q]; os.stat=stat
'''
NODE='''const L=process.env.REBUILD_OPENED;if(L){const fs=require('fs'),path=require('path'),R=process.env.REBUILD_INSIDE.split(':'),S=new Set(),ap=fs.appendFileSync.bind(fs);
const P=new Set((process.env.REBUILD_PRODUCTS||'').split(':')),ex=fs.existsSync.bind(fs);
const say=(k,p)=>{try{if(typeof p!=='string'&&!(p instanceof URL))return;p=path.resolve(p instanceof URL?require('url').fileURLToPath(p):p);if(P.has(p)&&k==='read'&&!ex(p)){ap(L,'early-read\\t'+path.basename(process.argv[1]||'node')+'\\t'+p+'\\n');return}if(S.has(k+p)||/^\\/(proc|dev|sys)/.test(p)||R.some(q=>p===q||p.startsWith(q+'/')))return;S.add(k+p);ap(L,k+'\\t'+path.basename(process.argv[1]||'node')+'\\t'+p+'\\n')}catch{}};
for(const[n,k]of[['readFileSync','read'],['openSync','read'],['existsSync','look'],['writeFileSync','write'],['readdirSync','list']]){const f=fs[n];fs[n]=function(p,...a){say(k,p);return f.call(this,p,...a)}}}
'''
def git(root,*a,raw=False): r=subprocess.run(["git","-C",root,*a],capture_output=True); return r.stdout if raw else r.stdout.decode(errors="replace").strip()
def room():
    """bytes above which nothing more is started beside a running step"""
    try: total=int(open("/sys/fs/cgroup/memory.max").read())
    except Exception: total=next(int(l.split()[1])*1024 for l in open("/proc/meminfo") if l.startswith("MemTotal"))
    return .55*total
def used():
    """bytes this computer's programs hold, where a limit is set for them"""
    try: return next(int(l.split()[1]) for l in open("/sys/fs/cgroup/memory.stat") if l.startswith("anon "))
    except Exception: return 0
def stand_in(root,at,files,env):
    """--past: puts committed products back, and the meshes among them where the drawing scripts look"""
    M=[]
    for f in files:
        b=git(root,"show",f"{at}:{f}",raw=True)
        if b: open(f"{root}/{f}","wb").write(b); f.startswith("v2/mesh/") and M.append(os.path.basename(f)[:-4])
    if M: subprocess.run(["python","v2/meshes.py","unpack",*M],cwd=root,env={k:v for k,v in env.items() if k!="REBUILD_OPENED"},stdout=subprocess.DEVNULL)
def mesh_of(b): return np.load(io.BytesIO(b)) if b else None
def points(Z,i):
    if Z is None or i+":v" not in Z: return None
    V=Z[i+":v"]; return V/1000. if V.dtype.kind=="i" else V.astype(float)
def solids_differ(root,m,at):
    """rebuilt against committed, kind by kind"""
    a=json.loads(git(root,"show",f"{at}:v2/out/{m}.json",raw=True)); b=json.load(open(f"{root}/v2/out/{m}.json")); A={p["id"]:p for p in a["parts"]}; B={p["id"]:p for p in b["parts"]}
    ZA=mesh_of(git(root,"show",f"{at}:v2/mesh/{m}.npz",raw=True)); ZB=np.load(f"{root}/v2/mesh/{m}.npz"); out=[f"{m}: {len(A)} kinds committed, {len(B)} made now"]; same=0
    for i in sorted(set(A)-set(B)): out.append(f"  {i}: committed, not made now")
    for i in sorted(set(B)-set(A)): out.append(f"  {i}: made now, not in the commit")
    for i in sorted(set(A)&set(B)):
        p,q=A[i],B[i]; d=[]
        for k in("mat","group","name"):
            if p.get(k)!=q.get(k): d.append(f"{k} {p.get(k)!r} -> {q.get(k)!r}")
        if len(p["T"])!=len(q["T"]): d.append(f"pieces {len(p['T'])} -> {len(q['T'])}")
        else:
            t=abs(np.array(p["T"],float)-np.array(q["T"],float)).max()
            if t>.002: d.append(f"places differ by up to {t:.3f}")
        v,w=p.get("vol_mm3") or 0,q.get("vol_mm3") or 0
        if abs(v-w)>max(.02,.0005*abs(v)): d.append(f"volume {v:g} -> {w:g} mm3")
        x,y=points(ZA,i),points(ZB,i)
        if x is None or y is None: x is None and d.append("no committed mesh"); y is None and d.append("no mesh made now")
        else:
            s=max(abs(x.min(0)-y.min(0)).max(),abs(x.max(0)-y.max(0)).max())
            if s>.02: d.append(f"outer measures differ by {s:.2f} mm")
            elif not d and (x.shape!=y.shape or abs(x-y).max()>.002):      # the kernel may hand out the same faces in another order
                from scipy.spatial import cKDTree as KD; h=max(KD(x).query(y)[0].max(),KD(y).query(x)[0].max())
                if h>.002: d.append(f"same size and volume, corners of the mesh up to {h:.3f} mm apart")
        if d: out.append(f"  {i}: "+"; ".join(d))
        else: same+=1
    other=sorted(k for k in set(a)|set(b) if k not in("parts","module") and json.dumps(a.get(k),sort_keys=True)!=json.dumps(b.get(k),sort_keys=True))
    if other: out.append("  other entries of the list differ: "+", ".join(other))
    out[0]+=f", {same} the same"; return out,same==len(A)==len(B) and not other
def whole_order():
    """the folder order/, with the draft standing in for main.json as long as that is not there"""
    d=SRC+"/order"
    if os.path.exists(d+"/main.json"): return d
    import tempfile; t=tempfile.mkdtemp(); [shutil.copy(f"{d}/{f}",t) for f in os.listdir(d) if f.endswith(".json")]; os.replace(t+"/main.draft.json",t+"/main.json"); print("order/main.json is not there; the draft stands in for it",flush=True); return t
def proof(): return subprocess.call([sys.executable,"-u",SRC+"/order/prove.py","--steps","--moving","--finer","--loose","-v","-j",str(os.environ.get("REBUILD_CPUS") or os.cpu_count()),"--mesh",SRC+"/v2/mesh","--order",whole_order(),"--cache",os.path.expanduser("~/proof.cache")])
def read_order():
    """reads the whole order without sweeping: does every piece arrive once, and is the finished leg v2/out?"""
    sys.path.insert(0,SRC+"/order"); import prove as p,importlib.util as u
    sp=u.spec_from_file_location("layout",SRC+"/v2/layout.py"); p.LAY=u.module_from_spec(sp); sp.loader.exec_module(p.LAY)
    p.L=p.Leg(SRC+"/v2/out",SRC+"/v2/mesh",SRC+"/order"); mods=sorted({k[0] for k in p.L.kinds}); d=whole_order()
    O=p.Order(d,mods); O.run(); c=collections.Counter(q[2] for q in O.no); print(f"{p.L.N} pieces, {len(O.moves)} moves read; "+(", ".join(f"{n} {k}" for k,n in c.most_common()) or "nothing refused")); [print("  ",q[0],q[1],q[2],q[3][:240]) for q in O.no[:60]]
    print("read only: whether the ways are free is the proof's question (--long)"); lost=[t for _,t in p.L.lost]+[f"{m}: {t}" for m,t in p.L.bad]; [print("  ",t) for t in lost[:40]]; return 1 if O.no or lost else 0
def main():
    if "--read-order" in sys.argv: sys.exit(read_order())
    if "--proof" in sys.argv: sys.exit(proof())
    A=argparse.ArgumentParser(); A.add_argument("folder",nargs="?"); A.add_argument("--long",action="store_true"); A.add_argument("--only",default=""); A.add_argument("--past",action="store_true"); A.add_argument("--every",action="store_true"); A.add_argument("--from-solids",action="store_true",dest="taken"); A.add_argument("--list",action="store_true"); A.add_argument("--at",default="HEAD"); A.add_argument("-j",type=int,default=2); a=A.parse_args(); S=steps()
    if a.list or not a.folder: [print(f"{n:10}{'(--long) ' if s['long'] else ''}{s['what']}"+(f"; needs {', '.join(s['needs'])}" if s["needs"] and len(s["needs"])<6 else "")) for n,s in S.items()]; return 0
    only=[q for q in a.only.split(",") if q]; bad=[q for q in only if q not in S]
    if bad: sys.exit(f"no such step: {', '.join(bad)}")
    if not os.environ.get("FARM_CPUS"): sys.path.insert(0,SRC+"/v2"); sys.dont_write_bytecode=True; import slot; main.held=slot.slot("check"); main.held.__enter__()      # on a shared computer the whole run is one heavy job; its steps (SLOT_HELD) wait for nobody
    F=os.path.abspath(a.folder); root,home,said=F+"/leg",F+"/home",F+"/said"
    if os.path.exists(F) and os.listdir(F) and not only: sys.exit("the folder is not empty; give a new one")
    if only and not os.path.exists(root): sys.exit("--only needs a folder where the rest has run")
    if not only:
        os.makedirs(said); os.makedirs(home+"/py")
        if subprocess.run(["git","clone","-q",SRC,root]).returncode or subprocess.run(["git","-C",root,"checkout","-q","--detach",git(SRC,"rev-parse",a.at)]).returncode: sys.exit("the clone failed")
        os.symlink(os.path.realpath(os.path.expanduser("~/shop")),home+"/shop"); open(home+"/py/sitecustomize.py","w").write(HOOK); open(home+"/py/opened.cjs","w").write(NODE)
        [os.remove(f"{root}/{q}") for q in PRODUCTS if os.path.exists(f"{root}/{q}")]
    at=git(root,"rev-parse","--short","HEAD"); t0=time.time(); say=lambda *x:(print(*x,flush=True),open(said+"/summary.txt","a").write(" ".join(map(str,x))+"\n")); shop=os.path.realpath(home+"/shop")
    say(f"the leg at commit {at}, made again in an empty folder; {time.strftime('%d %B %Y %H:%M')}")
    env={k:v for k,v in os.environ.items() if k in("REBUILD_CPUS","FARM_CPUS","PATH","LANG","LC_ALL","TERM","LD_LIBRARY_PATH","MAMBA_ROOT_PREFIX","CHROMIUM")}      # no switch left over from somebody's shell
    env.update(HOME=home,PYTHONPATH=home+"/py",NODE_OPTIONS="--require "+home+"/py/opened.cjs",PYTHONDONTWRITEBYTECODE="1",SLOT_HELD="1",V2_KEEP="0",REBUILD_PRODUCTS=":".join(f"{root}/{q}" for q in PRODUCTS),OMP_NUM_THREADS="1",TMPDIR=home+"/tmp",npm_config_cache=home+"/npm",REBUILD_INSIDE=":".join([root,home+"/py",home+"/npm",home+"/tmp",shop,home+"/shop",sys.prefix,"/usr","/lib","/lib64","/etc","/nix","/bin"])); os.makedirs(home+"/tmp",exist_ok=True)
    state=json.load(open(said+"/state.json")) if os.path.exists(said+"/state.json") else {}; want=[n for n,s in S.items() if (n in only if only else a.long or not s["long"])]; run={}; tries=collections.Counter(); lent=collections.defaultdict(set); left=list(want); before=set(git(root,"status","--porcelain","-uall").splitlines())
    def start(n):
        log=open(f"{said}/{n}.log","w"); e=dict(env,REBUILD_OPENED=f"{said}/{n}.opened"); os.path.exists(e["REBUILD_OPENED"]) and os.remove(e["REBUILD_OPENED"])
        def go():
            import resource; resource.setrlimit(resource.RLIMIT_CORE,(0,0)); os.nice(10); os.setsid()
        q_=[" ".join("'"+q.replace("'","'\\''")+"'" for q in c) for c in S[n]["cmd"]]; sh=" && ".join(q_) if n not in SOLIDS else " && ".join(q_[:-1])+f"; c=$?; {q_[-1]} || exit 1; exit $c"; run[n]=(subprocess.Popen(["bash","-c",sh],cwd=root,env=e,stdout=log,stderr=subprocess.STDOUT,preexec_fn=go),time.time())
    if a.taken and not only:      # the short form: the shapes, the cables' bends and the loom's record are the committed ones, everything after them is made anew. Its last line says so
        T_=[*SOLIDS,"cables","record"]; stand_in(root,at,[f for n in T_ for f in MADE_BY[n]],env); want=[n for n in want if n not in T_]; left=list(want); [state.__setitem__(n,dict(end="taken",usable=True)) for n in T_]; before=set(git(root,"status","--porcelain","-uall").splitlines()); say("TAKEN AS COMMITTED, not drawn again: "+", ".join(T_))
    broken=[]      # after the first of these the run cannot end with 0 any more: without --past, --every or --only nothing further is started, what runs already ends
    while left or run:
        if broken and left and not(a.past or a.every or only): say(f"STOPPED  {broken[0]}: this can no longer end as committed. Not started: {', '.join(left)}. --past goes on and finds all breaks at once"); [state.__setitem__(n,dict(end="not run",why="stopped before it")) for n in left]; left=[]
        for n in list(left):
            if any(q in want and q not in state and (q in left or q in run) or q in run or q in left for q in S[n]["needs"]): continue
            lost=[q for q in S[n]["needs"] if state.get(q,{}).get("end")!="ran" and not (q in state and state[q].get("usable"))]
            if lost and not only and not a.past: state[n]=dict(end="not run",why="needs "+", ".join(lost)); say(f"NOT RUN  {n}: needs {', '.join(lost)}"); left.remove(n); continue
            solid=n in SOLIDS; busy=len(run)
            if busy>=a.j or (not solid and busy) or (busy and any(q not in SOLIDS for q in run)) or (busy and used()>room()): break
            state.pop(n,None); start(n); left.remove(n)
        for n,(p,t) in list(run.items()):
            c=p.poll(); s=time.time()-t; late=s>S[n]["limit"]
            if c is None and not late: continue
            if c is None: os.killpg(p.pid,signal.SIGKILL); p.wait()
            run.pop(n); r=dict(seconds=round(s),code=c,end="LATE, stopped, says nothing" if late else "ran" if c==0 else "KILLED" if c in(137,-9,247) else "FAILED"); state[n]=r
            early=sorted({tuple(l.split("\t")) for l in (open(f"{said}/{n}.opened",errors="replace").read().split("\n") if os.path.exists(f"{said}/{n}.opened") else []) if l.startswith("early-")}); r["early"]=[f"{b} {'read' if k=='early-read' else 'looked for'} {os.path.relpath(q,root)}" for k,b,q in early if b!="meshes.py" or k=="early-read"]      # the packer looks whether the file it is about to write is there
            if any(k=="early-read" for k,_,_ in early): r["end"]="FAILED"; r["leans"]=True
            asked={os.path.relpath(q,root) for k,_,q in early if k=="early-read"}
            if a.past and asked and tries[n]<6:      # lend it what it asked for, and see how far it comes then
                tries[n]+=1; whole={g for q in asked for L in MADE_BY.values() if q in L for g in L}; lent[n]|=whole; stand_in(root,at,sorted(whole),env); say(f"FAILED   {n}, {s:.0f} s: asked for {', '.join(sorted(asked))}, a product of an earlier build; lent to it, once more"); left.insert(0,n); state.pop(n); os.replace(f"{said}/{n}.log",f"{said}/{n}.{tries[n]}.log"); continue
            if n in SOLIDS:
                try:
                    if os.path.getmtime(f"{home}/v2/out/{n}.npz")<t: raise OSError("no solids were written")
                    d,same=solids_differ(root,n,at); r["usable"]=c in(0,1) and not late and not r.get("leans"); r["same"]=same; open(f"{said}/{n}.differs","w").write("\n".join(d)+"\n"); r["solids"]=d[0]
                except Exception as x: r.update(usable=False,same=False,solids=f"{n}: nothing to compare ({type(x).__name__})"); open(f"{said}/{n}.differs","w").write(r["solids"]+"\n")
            if lent[n]: r["lent"]=sorted(lent[n]); r["end"]="LEANS" if r["end"]=="ran" else r["end"]
            if a.past and n in MADE_BY and (r["end"] not in("ran","LEANS") or n in SOLIDS and not r.get("usable")): stand_in(root,at,MADE_BY[n],env); r["usable"]=r["stood_in"]=True
            now=set(git(root,"status","--porcelain","-uall").splitlines()); r["files"]=sorted(q for q in now-before); before|=now
            last=[q for q in open(f"{said}/{n}.log",errors="replace").read().strip().split("\n") if q][-1:]; say(f"{r['end']:9}{n}, {s:.0f} s"+(f"; {r['solids']}" if "solids" in r else "")+("" if c==0 else f"; "+("stopped from outside, says nothing; " if r["end"]=="KILLED" else "")+f"code {c}, last line: {last[0][:200] if last else 'none'}")+(f"; drawn only with {', '.join(r['lent'])} lent to it" if r.get("lent") else "")+("; THE COMMITTED ONE STANDS IN for the steps after it" if r.get("stood_in") else "")); json.dump(state,open(said+"/state.json","w"),indent=1)
            if r["end"]!="ran" or n in SOLIDS and not r.get("same"): broken.append(f"{n} "+("came out different" if r["end"]=="ran" else "did not run to its end"))
        time.sleep(1)
    # what differs from the commit, what was read outside, what was not made
    D=git(root,"status","--porcelain","-uall").splitlines(); who={q:n for n,r in state.items() for q in r.get("files",[])}
    with open(said+"/differs.txt","w") as f:
        f.write(f"Files of the repository that came out different from commit {at}, and new ones, with the step that wrote them\n"); [f.write(f"{q}   ({who.get(q,'?')})\n") for q in D]; f.write("\nSolids, kind by kind\n"); [f.write(open(f"{said}/{m}.differs").read()) for m in SOLIDS if os.path.exists(f"{said}/{m}.differs")]
    json.dump({m:at for m in SOLIDS if state.get(m,{}).get("same")},open(said+"/drawn.json","w"),indent=1)      # these came out as committed: for v2/drawn.json, see making/one_commit.py
    O=collections.defaultdict(set); W=set()
    for n in S:
        p=f"{said}/{n}.opened"
        for l in(open(p,errors="replace").read().split("\n") if os.path.exists(p) else []):
            if l.count("\t")!=2: continue
            k,by,q=l.split("\t")
            if k.startswith("early-"): continue
            q=q.replace(home,"~") if q.startswith(home) else q.replace(os.path.expanduser("~"),"(the owner's home)"); (W.add(q) if k=="write" else O[q].add(f"{n}: {by} ({k})"))
    for q in [q for q in O if any(w.startswith(q+"/") for w in W)]: del O[q]      # only folders of what this run wrote
    with open(said+"/outside.txt","w") as f:
        f.write("Asked for outside the clone and the tools. ~ is the run's own empty home folder: what is read there and was not written by this run is missing for a stranger.\nPrograms that are neither Python nor Node are not watched.\n"); [f.write(f"{'written here too ' if q in W else 'NOT WRITTEN HERE '}{q}   {'; '.join(sorted(b)[:4])}\n") for q,b in sorted(O.items(),key=lambda z:(z[0] in W,z[0]))]
    say(""); failed=[n for n in want if state.get(n,{}).get("end")!="ran"]; say(f"{len(want)-len(failed)} of {len(want)} steps ran"+(f"; not: {', '.join(failed)}" if failed else "")+f"; {time.time()-t0:.0f} s"); odd=[m for m in SOLIDS if m in state and state[m]["end"]!="taken" and not state[m].get("same")]
    E=[(n,q) for n in S for q in state.get(n,{}).get("early",[])]; [say(f"ASKED FOR A PRODUCT OF AN EARLIER BUILD: {n}: {q}"+("" if " read " in q else "; went on without it")) for n,q in E]
    say("solids: taken as committed, not drawn again") if a.taken and not only else say(f"solids as committed: {sum(bool(state.get(m,{}).get('same')) for m in SOLIDS)} of {len(SOLIDS)} sections"+(f"; different: {', '.join(odd)}" if odd else "")); say(f"files of the repository that came out different or new: {len(D)} (said/differs.txt)"); say(f"asked for outside, not made by this run: {sum(q not in W for q in O)} (said/outside.txt)")
    if any(state.get(n,{}).get("stood_in") or state.get(n,{}).get("lent") for n in S): say("Run with --past: what broke was replaced by its committed product so that the steps after it could be tried. This is a search for breaks, not a rebuild.")
    say("NOT MADE AGAIN, taken from stored results:")
    for what,fs,how,step in STORED:
        if step and state.get(step,{}).get("end")=="ran": continue
        c=git(root,"log","-1","--format=%h, %cd","--date=format:%d %B %H:%M",at,"--",*fs); fresh=named(root,fs[0]); say(f"  {what}: from commit {c or 'none: it is not in the repository'}"+(f", made for the solids of {fresh}" if fresh else "")+f". Made by {how}")
    ok=not failed and not odd and not D; say(("MADE AGAIN FROM THE COMMITTED SOLIDS: every step after them ran and everything is as committed, except what is named above as stored. That the solids come out of their scripts was not tried here" if a.taken and not only else "REBUILT: every step ran and everything is as committed, except what is named above as stored") if ok else "NOT THE SAME: see above"); return 0 if ok else 1
def named(root,f):
    try: d=json.load(open(f"{root}/{f}")); return str(d.get("solids_of_commit") or d.get("commit") or d.get("made_from") or ", ".join(sorted({v["commit"] for v in d.values() if isinstance(v,dict) and v.get("commit")})))
    except Exception: return ""
if __name__=="__main__": sys.exit(main())
