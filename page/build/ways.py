"""Which piece can come when, for every order a visitor may choose.   python page/build/ways.py OUT.json [-j 2] [--cache FILE] [--main order/main.json]
Nothing is listed here by hand. The way of every piece, its bench, its moves and its fits are read from order/*.json; the shapes from v2/out and v2/mesh.
order/prove.py (the prover's program, imported, not copied) asks whether a piece comes in past those that stand there IN THE RECORDED ORDER. Here the same functions ask it for every other piece of the same bench too:
those that come later, and those that may stand in another place. So the page can answer in any order.
Coarser than the proof: a bite narrower than WIDE is not seen. The proof of the order itself stays with order/prove.py.
OUT.json: benches -> units (one piece, or a finished bench) and events (arrive, move), each with
  hit  [unit, pose, piece of it]     that unit, standing in that pose, is in the way
  on   [unit, sort]                  that unit is screwed, pressed, glued .. to it by a declared fit, and came later
  near [unit]                        came later and touches it; only for ways the record does not state, where nothing can be computed
  rub  [unit, pose, much]            (mm of width for an arrival, mm3 of growth for a move) in the way in the recorded order itself: the record or the drawing is not right yet"""
import sys,os,json,time,argparse,collections,hashlib,gzip
sys.dont_write_bytecode=True; ROOT=os.environ.get("LEG_ROOT") or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0,ROOT+"/order")
import numpy as np, prove as P
WIDE=.21                                                                   # mm: narrowest bite that counts here (order/prove.py: 0.03 to 0.13)
HOLDS=("thread","press","glue","solder","weld","moulded")
def box_of(I,R): b=np.concatenate([P.L.box[i]@R.T for i in I]); return b.min(0),b.max(0)
def excuse(a,b,turns):
    f=FITS.get(tuple(sorted((a,b)))); return 0 if f is None else {"thread":2 if turns else 0,"press":2,"soft":3}.get(f[0],1)
def job_line(a):
    """unit I in along d past unit J: first bite found, biggest neighbours first. flex: it gives way by so much"""
    I,J,d,turns,flex=a; L=P.L; d=np.array(d); R=P.basis(-P.unit(d)); q=[]
    bi={i:(lambda b:(b.min(0),b.max(0)))(L.box[i]@R.T) for i in I}
    for j in J:
        b=L.box[j]@R.T; l,h=b.min(0),b.max(0)
        for i in I:
            c,e=bi[i]; x=np.minimum(h[:2],e[:2])-np.maximum(l[:2],c[:2])
            if x.min()>=WIDE and h[2]>c[2]+WIDE: q.append((-float(x[0]*x[1]),i,j))
    for _,i,j in sorted(q):
        x=excuse(L.kind(i),L.kind(j),turns)
        try: s,w,deep,p,core,far,dia=P.passes(i,j,d,0.,x)
        except ValueError: x=0; s,w,deep,p,core,far,dia=P.passes(i,j,d,0.,0)               # a declared fit, but the two do not overlap at all
        if not P.blocks(s,w) or s<=flex: continue
        if x==2 and turns and not P.blocks(far,w) and s<=P.band_of(dia): continue           # its own thread
        return i,j,round(s,2),round(deep,2)
    return None
def job_move(a):
    """unit I turns or slides past unit J"""
    I,J,q,skip=a; L=P.L; n=max(2,int(abs(q[3])/2)+1) if q[0]=="turn" else 2; Ms=[P.along_path(q,k/n) for k in range(n+1)]
    for i in I:
        C=np.array([L.box[i]@M[:,:3].T+M[:,3] for M in Ms]); pad=np.linalg.norm(C[1]-C[0],axis=-1).max()/2 if q[0]=="turn" else 0.; lo,hi=C.min((0,1))-pad,C.max((0,1))+pad
        for j in J:
            if j in skip or (L.lo[j]>hi).any() or (L.hi[j]<lo).any(): continue
            v=P.job_path((i,j,q)); few=min(P.MIN,.02*min(np.prod(L.hi[z]-L.lo[z]) for z in(i,j)))
            if v is not None and v[0]>max(few,.02): return i,j,v[0],v[1]
    return None
def job_touch(a):
    I,J=a; L=P.L
    for i in I:
        for j in J:
            if (L.lo[i]-P.TOUCH<=L.hi[j]).all() and (L.hi[i]+P.TOUCH>=L.lo[j]).all():
                v=P.at_rest((i,j))
                if v is None or v>=0: return True
    return False
def read(main,mesh,order=ROOT+"/order"):
    """the prover's own reading of lists, meshes and records; the leg's order may stand in another file while main.json is not there"""
    global FITS
    P.L=P.Leg(ROOT+"/v2/out",mesh)
    if P.L.lost: sys.exit("SECTION MISSING: "+"; ".join(t for _,t in P.L.lost))
    if P.L.bad: print(f"  {len(P.L.bad)} complaints about meshes, first: {P.L.bad[0]}")
    import tempfile,shutil
    with tempfile.TemporaryDirectory() as t:
        for M in P.MODS:
            if not os.path.exists(f"{order}/{M}.json"): sys.exit(f"RECORD MISSING: order/{M}.json")
            shutil.copy(f"{order}/{M}.json",t)
        shutil.copy(main,t+"/main.json"); O=P.Order(t,P.MODS)
    O.run(); FITS=O.fits; P.L.e=np.maximum(P.L.e,WIDE-.01); return O
def benches(O):
    """units and events of every bench, from the prover's list of moves and swings"""
    L=P.L; who=lambda i:(L.P[i]["k"],L.P[i]["n"]); own=lambda i:L.at[L.P[i]["k"]][L.P[i]["n"]] if L.P[i]["k"] in L.at else None; out={}; num={x:n for n,x in enumerate(O.steps)}
    done=collections.defaultdict(list)
    for m in O.moves:
        if "start" in m or "remove" in m["t"] or L.P[m["body"][0]]["k"][0]=="tool": continue     # a screw turned home is in the swings as well; tools are no part of the leg
        done[m["bench"]].append(("arrive",m["step"],m))
    bench_of={x:b for b,X in O.bench.items() for x in X}
    for s in O.swings: done[bench_of[s["step"]]].append(("move",s["step"],s))
    seq=lambda b:O.called if b=="leg" and O.main else O.bench[b]
    for b,E in done.items():
        at={x:n for n,x in enumerate(seq(b))}; E.sort(key=lambda e:at.get(e[1],1e9)); place={}; units=[]                                         # place: piece -> its unit
        for kind,x,m in E:
            if kind=="arrive": u=dict(name=m["name"],set={who(i) for i in m["body"]},bench=m["name"].startswith("bench:")); units.append(u); [place.__setitem__(w,u) for w in u["set"]]
            else:
                I={who(i) for i in m["I"]}
                for u in {id(place[w]):place[w] for w in I if w in place}.values():
                    if not u["set"]<=I:                                      # pieces of it move by themselves: units of their own that came with it
                        for w in sorted(u["set"]&I): v=dict(name=None,set={w},bench=False,rides=u); units.append(v); place[w]=v
                        u["set"]-=I
        units=[u for u in units if u["set"]]; ix={id(u):n for n,u in enumerate(units)}; ev=[]
        for u in units: u["poses"]=[]; u["born"]=None
        for kind,x,m in E:
            J=m["body"] if kind=="arrive" else m["J"]; U=list({ix[id(place[who(i)])] for i in J}); I=m["body"] if kind=="arrive" else m["I"]
            e=dict(kind=kind,step=x,units=sorted(U),way=m.get("way") or m.get("t",{}).get("way") or O.steps[x].get("way"),d=None if kind=="move" or m["d"] is None else np.round(P.unit(m["d"]),6).tolist(),q=m.get("q"),now={})
            e["I"]={n:[i for i in I if ix[id(place[who(i)])]==n] for n in U}; e["J"]={n:[i for i in J if ix[id(place[who(i)])]==n] for n in U}; e["skip"]=set(m.get("skip",())); e["soft"]=set(m.get("tails") or m.get("soft") or ())
            e["now"]={n:len(u["poses"])-1 for n,u in enumerate(units) if u["poses"] and n not in U}                                              # what stood there, and in which pose
            for n in U: units[n]["poses"].append(e["J"][n]); units[n]["born"]=len(ev) if units[n]["born"] is None else units[n]["born"]
            ev.append(e)
        out[b]=(units,ev)
    return out
def floor():
    import importlib.util as u; q=u.spec_from_file_location("layout",ROOT+"/v2/layout.py"); L=u.module_from_spec(q); q.loader.exec_module(L)
    if not hasattr(L,"FLOOR_Z"): sys.exit("v2/layout.py states no FLOOR_Z: nobody knows how high the leg stands")
    return L.FLOOR_Z,{k:getattr(L,k) for k in "KNEE_Z ANKLE_Z K_EYE K_TRUN A_EYE A_TRUN".split()}
GAP=object()
def keep(f):
    q=lambda v:v if v is None or isinstance(v,(bool,int,float,str)) else [q(x) for x in v] if isinstance(v,(tuple,list)) else v.item()
    t=json.dumps({k.hex():q(P.KNOWN[k]) for k in sorted(P.USED)},separators=(",",":")).encode(); old=gzip.open(f).read() if os.path.exists(f) else b""
    if t!=old: os.makedirs(os.path.dirname(f),exist_ok=True); open(f,"wb").write(gzip.compress(t,9,mtime=0))
def main():
    A=argparse.ArgumentParser(); A.add_argument("out"); A.add_argument("-j",type=int,default=2); A.add_argument("--cache",default=os.path.expanduser("~/v2/log/page-ways.cache")); A.add_argument("--main",default=ROOT+"/order/main.json"); A.add_argument("--mesh",default=ROOT+"/v2/mesh"); A.add_argument("--keep",help="answers that go along with the repository (json.gz): read first, and written again with exactly those this state needs"); A.add_argument("--dry",action="store_true"); A.add_argument("--have",action="store_true",help="work out no ways that are not remembered yet: the page then says of them that it is not known"); a=A.parse_args(); t=time.time()
    O=read(a.main,a.mesh); L=P.L; W=benches(O); P.KNOWN=P.known(a.cache); a.keep and os.path.exists(a.keep) and [P.KNOWN.setdefault(bytes.fromhex(k),v) for k,v in json.load(gzip.open(a.keep)).items()]; P.USED=set(); P.FRESH=[0]; P.SAVED[:]=[time.time(),a.cache]
    q=np.zeros((3,3)); r=P.raster(q,np.zeros((1,3),np.int32),0.,0.,1.,2,2,1.); P.struck(r,r,0.,r,r,0.,0,0.,P.NONE); P.square(r)
    sg=lambda I:hashlib.md5(b"".join(L.P[i]["sig"] for i in I)).digest(); line=[];lo=[];move=[];mo=[];touch=[];to=[]; boxes={}
    def box(I):
        k=tuple(I)
        if k not in boxes: boxes[k]=(L.lo[I].min(0),L.hi[I].max(0),np.concatenate([L.box[i] for i in I]))
        return boxes[k]
    flex=lambda i:((O.J[L.P[i]["k"][0]]["kinds"].get(L.P[i]["k"][1]) or {}).get("flex") or {}).get("mm") or 0.
    fitkey=lambda I,J,tu:repr(sorted({(L.kind(i),L.kind(j),excuse(L.kind(i),L.kind(j),tu)) for i in I for j in J if tuple(sorted((L.kind(i),L.kind(j)))) in FITS})) if len(I)*len(J)<4000 else repr(len(FITS))
    for b,(U,E) in W.items():
        for e in E:
            e["hit"],e["on"],e["near"],e["rub"],e["gap"]=[],[],[],[],[]; fx=flex(e["J"][e["units"][0]][0]) if len(e["units"])==1 and len(e["J"][e["units"][0]])==1 else 0.
            e["fx"]=fx; judged=e["kind"]=="move" or (e["d"] is not None and e["way"] in P.JUDGED); e["judged"]=judged; I=[i for n in e["units"] for i in e["I"][n] if i not in e["soft"]]
            if e["d"] is not None and judged and I: R=P.basis(-P.unit(e["d"])); c=np.concatenate([box([i])[2] for i in I])@R.T; l,h=c.min(0),c.max(0)
            for n,u in enumerate(U):
                if n in e["units"]: continue
                for k,J in enumerate(u["poses"]):
                    if e["soft"]: J=[j for j in J if j not in e["soft"]]              # tied back while this comes in, as its step says
                    if not judged or not I or not J: continue
                    if e["kind"]=="arrive":
                        z=box(J)[2]@R.T
                        if (z[:,:2].min(0)>=h[:2]).any() or (z[:,:2].max(0)<=l[:2]).any() or z[:,2].max()<=l[2]: continue
                        line.append((tuple(I),tuple(J),tuple(e["d"]),e["way"]=="turns",fx)); lo.append((e,n,k))
                    else: move.append((tuple(I),tuple(J),e["q"],frozenset(e["skip"]))); mo.append((e,n,k))
        for n,u in enumerate(U):
            for m in range(n):
                x,y=u["poses"][-1],U[m]["poses"][-1]; p,s=box(x),box(y)
                if (p[0]-P.TOUCH<=s[1]).all() and (p[1]+P.TOUCH>=s[0]).all(): touch.append((tuple(x),tuple(y))); to.append((b,m,n))
    size=lambda a:(len(a[0])*len(a[1]))**.5; print(f"  {L.N} pieces, {len(W)} benches, {sum(len(e) for _,e in W.values())} arrivals and moves; to look at: {len(line)} ways, {len(move)} swings, {len(touch)} contacts; {time.time()-t:.0f} s",flush=True)
    if a.dry: return
    for ask,own,f,key in((line,lo,job_line,lambda q:P.key("line1",WIDE,sg(q[0]),sg(q[1]),q[2:],fitkey(q[0],q[1],q[3]))),(move,mo,job_move,lambda q:P.key("move1",sg(q[0]),sg(q[1]),q[2],sg(sorted(q[3])) if q[3] else 0)),(touch,to,job_touch,lambda q:P.key("touch1",sg(q[0]),sg(q[1])))):
        K=[key(q) for q in ask]
        if a.have and f is not job_touch:
            X=[P.KNOWN.get(k,GAP) for k in K]; [e["gap"].append([n,k]) for (e,n,k),x in zip(own,X) if x is GAP and e["now"].get(n)!=k]; gaps=sum(x is GAP for x in X); X=[None if x is GAP else x for x in X]; print(f"  {f.__name__}: {gaps} of {len(X)} NOT WORKED OUT, the page will say so",flush=True)
        else: X=P.shared(f,ask,K,a.j,size)
        print(f"  {f.__name__}: {len(ask)} answers, {sum(x is not None and x is not False for x in X)} yes; {time.time()-t:.0f} s",flush=True)
        if f is job_touch: T=collections.defaultdict(lambda:collections.defaultdict(set)); [(T[b][m].add(n),T[b][n].add(m)) for (b,m,n),x in zip(own,X) if x]
        else:
            for (e,n,k),x in zip(own,X):
                if x: (e["rub"] if e["now"].get(n)==k else e["hit"]).append([n,k,round(float(x[2]),2)])
    P.SEEN and P.save(); a.keep and not a.have and keep(a.keep); NB=collections.defaultdict(set); [(NB[b,m].add(n),NB[b,n].add(m)) for b,m,n in to]
    order=[k for M in P.MODS for k in L.kinds if k[0]==M]; first={};c=0
    for k in order: first[k]=c; c+=len(L.at.get(k,[]))
    gid=lambda w:first[w[0]]+w[1]; res={}; none=dict(judged=0,reason=0)
    for b,(U,E) in W.items():
        owner=[u["born"] for u in U]
        for x,e in enumerate(E):
            for n in e["units"]:
                for m in T[b][n] if e["judged"] else sorted(NB[b,n]):          # without a stated straight way nobody has looked past what came later and lies about it: that is said, not guessed
                    if m in e["units"]: continue
                    if U[m]["born"]>x:                                   # came later and touches it
                        f=set() if m not in T[b][n] else {FITS.get(tuple(sorted((L.kind(i),L.kind(j)))),("",))[0] for i in e["J"][n] for j in U[m]["poses"][-1]}&set(HOLDS) if len(e["J"][n])*len(U[m]["poses"][-1])<2e5 else set()
                        if e["kind"]=="arrive" and f: e["on"].append([m,sorted(f)[0]])
                        elif not e["judged"] and m not in e["near"]: e["near"].append(m)
            none["judged" if e["judged"] else "reason"]+=1
        def delta(I):
            i=I[0]; T0=L.P[L.at[L.P[i]["k"]][L.P[i]["n"]]]["T"]; A=P.mul(L.P[i]["T"],P.inv(T0)); return None if abs(A-np.eye(3,4))[:,:3].max()<2e-5 and abs(A[:,3]).max()<.02 else np.round(A,6).ravel().tolist()
        st=lambda x:O.steps[x]
        res[b]=dict(units=[dict(**({"bench":u["name"][6:]} if u["bench"] else {}),pieces=sorted(gid(w) for w in u["set"]),poses=[delta(p) for p in u["poses"]],touch=sorted(T[b][n]),**({"rides":next(i for i,v in enumerate(U) if v is u["rides"])} if "rides" in u else {})) for n,u in enumerate(U)],
            events=[dict(kind=e["kind"],step=e["step"],units=e["units"],way=e["way"],**({"d":e["d"]} if e["d"] else {}),**({"q":[e["q"][0],*[list(z) if isinstance(z,tuple) else z for z in e["q"][1:]]]} if e["q"] else {}),known=bool(e["judged"]),**{z:e[z] for z in("hit","on","near","rub","gap") if e[z]}) for e in E])
    astray=[]                                                             # a unit that the records leave beside its place: it stands where the lists of solids have it, and how it gets there stays open
    for b,B in res.items():
        for n,u in enumerate(B["units"]):
            q=u["poses"][-1] if u["poses"] else None
            if q is None: continue
            A=np.array(q).reshape(3,4); d=-A[:,3]
            if abs(A[:,:3]-np.eye(3)).max()<2e-3 and abs(d).max()<.05: continue
            astray.append(f"{b}: {u.get('bench') or order[[k for k in range(len(order)) if first[order[k]]<=u['pieces'][0]][-1]][1]}"); u["poses"].append(None)
            B["events"].append(dict(kind="move",step="",units=[n],way="",q=["slide",[float(v) for v in d]],known=False,open=True))
    nm=lambda u:u.get("bench") or "/".join(order[[k for k in range(len(order)) if first[order[k]]<=u["pieces"][0]][-1]])
    open(os.path.splitext(a.out)[0]+"-touching.txt","w").write("step | bench | what comes | what it touches there on its own recorded way, at that very moment (arrive: width of the bite in mm, 0.21 mm and less is not counted; move: growth of the shared volume in mm3)\n"+"".join(f"{e['step']} ({e['kind']}) | {b} | {nm(B['units'][e['units'][0]])} | {'; '.join(f'''{nm(B['units'][n])} {mm}''' for n,k,mm in e['rub'])}\n" for b,B in res.items() for e in B["events"] if e.get("rub")))
    if astray: print(f"  {len(astray)} units are left beside their place by the records; the page puts them where v2/out has them and says that the way is not stated: "+"; ".join(astray[:8]))
    n=sum(len(b["events"]) for b in res.values()); rub=sorted({e["step"] for b in res.values() for e in b["events"] if e.get("rub")})
    said=[dict(section=q[0],step=q[1],sort=q[2],text=q[3]) for q in O.no if q[2] in("names","missing","twice","bench","gap","not in place")]
    json.dump(dict(about="made by page/build/ways.py from order/*.json and the solids; nothing here has been built",wide_mm=WIDE,floor=float(floor()[0]),joints=floor()[1],kinds=["/".join(k) for k in order],first=[first[k] for k in order],pieces=c,benches=res,refused_by_reading=said),open(a.out,"w"),separators=(",",":"))
    print(f"  {n} arrivals and moves: {none['judged']} with a stated way, {none['reason']} without one (soldered, laid, bent, poured). In the recorded order itself {len(rub)} steps do not pass here: {', '.join(rub[:12])}{' ..' if len(rub)>12 else ''}"); print(f"  the record cannot be read in {len(said)} places"); [print("   ",q["sort"],q["step"],q["text"][:200]) for q in said[:12]]; print(f"  {P.FRESH[0]} answers made now, {time.time()-t:.0f} s in all")
if __name__=="__main__": main()
