"""python order/nets.py            is every circuit closed on the drawn solids, and does no metal join two of them?
python order/nets.py -v         every link with its gap
python order/nets.py --off boards/v6_b loom/v6a_plug       what is cut when these pieces are missing (a plug left off: name its contacts)
python order/nets.py --near battery/lead_out "battery/plug_pin[0]"     what a piece touches: for writing a chain
python order/nets.py --gate     before a commit that touches a conductor: refuses every break and short in what is written; rows that wait are counted, not refused. The word CLOSED is only said when no row waits
python order/nets.py --test     planted cases: a lead that ends short, a wire cut in two, a missing contact, two nets that touch, a loose screw that bridges two, a joint nobody declared
python order/nets.py --order DIR --module boards

Reads order/nets.json. Several owners write it by hand: whoever changes it commits it at once and by itself; no script may write it. One row is one net:
  {"name": "pack plus", "owner": "boards", "dies": "what the wearer loses when it is open", "chain": ["battery/lead_out", "crimped", "battery/plug_pin[1]", "sprung", "boards/bat_blade[1]", ..], "branch": [[..], ..]}
Pieces and joints take turns. A joint is one word of JOINTS: the solids must stand within 0.02 mm. "board battery/board" is the one joint that is not seen: the copper inside that circuit board joins the two neighbours. It is taken as said, counted
and reported; but both neighbours must stand on that board. "inside" is the same for a bought part whose inner metal is not drawn: said, not seen.
A branch starts at a piece of the chain or of an earlier branch. A row with "todo" has a chain that its owner still has to write or to finish; it is counted and refuses. What is written of it is judged all the same.
A piece is judged by its bodies, so a wire cut in two is open although it is one piece on the list.
Short circuit: two bodies of different nets that touch, or one bare metal piece outside all nets that touches both. A wire (cable_..) is taken as covered along its length, so only its joints count; that its jacket rubs through is not seen.
"same" in a row names nets that are one by design (minus and earth).
Which way round: order/polarity.json has a row for every part with a plus and a minus. See polar() below. A part whose name says that it has one ("needs") and that no row covers is refused; so is one whose plus terminal lies in the
net named for its minus, and one whose printed mark sits at the wrong end. "said" in a row: no circuit is drawn there, the row is taken as said and counted. "todo": the ways to its nets still wait; a reversed part is refused all the same.
NOT SEEN: tracks inside boards, voltage, thickness, a wrong order in a plug that the row itself has wrong. Nothing here has been built or measured."""
import sys,os,json,re,argparse,collections
import numpy as np, manifold3d as m3
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); GAP=.0205      # 0.02, and what the meshes round off
JOINTS=("soldered","welded","crimped","sprung","screwed","pressed","touches")
METAL=re.compile("copper|solder|nickel|brass|gold|steel|bronze|titan|^al_|silver|iron"); COVER=re.compile("^cable_"); PATH=re.compile(r"^([a-z0-9_]+)/([A-Za-z0-9_ .+-]+?)(?:\[(\d+)\])?$")
class Solids:
    def __init__(s,root=R,mesh=None):
        s.K={}; s.M={}; s.B={}; s.root=root; s.dir=mesh or os.environ.get("V2_OUT") or os.path.expanduser("~/v2/out")
        for f in sorted(os.listdir(root+"/v2/out")):
            if f.endswith(".json"):
                for p in json.load(open(f"{root}/v2/out/{f}")).get("parts",[]): s.K[f"{f[:-5]}/{p['id']}"]=p
    def pieces(s,k): return [f"{k}[{i}]" for i in range(len(s.K[k]["T"]))]
    def names(s,a):
        q=PATH.match(a); k=q and f"{q[1]}/{q[2]}"
        if not q or k not in s.K: return []
        return s.pieces(k) if q[3] is None else [a] if int(q[3])<len(s.K[k]["T"]) else []
    def mat(s,a): return s.K[re.sub(r"\[\d+\]$","",a)]["mat"]
    def bodies(s,a):
        """connected bodies of one piece, in the leg; None: its mesh is not closed"""
        if a not in s.B:
            k,n=re.match(r"(.*)\[(\d+)\]$",a).groups(); m,i=k.split("/",1)
            if k not in s.M:
                f=f"{s.dir}/{m}.npz"; f=f if os.path.exists(f) else f"{s.root}/v2/mesh/{m}.npz"
                if "npz "+m not in s.M: s.M["npz "+m]=np.load(f) if os.path.exists(f) else {}
                z=s.M["npz "+m]; got=None
                if i+":v" in z:
                    V,F=z[i+":v"].astype(float),z[i+":f"]
                    for d in(4,3,2):
                        U,inv=np.unique(np.round(V,d),axis=0,return_inverse=True); f_=inv.reshape(-1)[F]; f_=f_[(f_[:,0]!=f_[:,1])&(f_[:,1]!=f_[:,2])&(f_[:,0]!=f_[:,2])]
                        q=m3.Mesh(U.astype("f4"),f_.astype("u4")); q.merge(); q=m3.Manifold(q)
                        if q.status()==m3.Error.NoError and q.volume()>0: got=[b for b in q.decompose() if b.volume()>1e-4]; break
                s.M[k]=got
            t=np.array(s.K[k]["T"][int(n)],float).reshape(3,4); s.B[a]=None if s.M[k] is None else [b.transform(t) for b in s.M[k]]
        return s.B[a]
def gap(a,b,lim=1.):
    p,q=a.bounding_box(),b.bounding_box()
    if any(p[i]>q[i+3]+lim or q[i]>p[i+3]+lim for i in range(3)): return lim
    return 0. if (a^b).volume()>1e-5 else float(a.min_gap(b,lim))
far=lambda g: f"gap {g:.2f} mm" if g<1 else "more than 1 mm apart"
def walk(S,chain,known,off):
    """bodies that lie on the way along a chain, and what is wrong with it. known: bodies this net has already"""
    bad=[]; seen=0; links=[]; at=None; back=[]
    for n,x in enumerate(chain):
        if n%2:
            if not(x in JOINTS or x=="inside" or x.startswith("board ") and S.names(x[6:])): return [f"'{x}' is no joint"],seen,{},links
            continue
        P=S.names(x)
        if not P: return [f"{x} is no piece"],seen,{},links
        P=[q for q in P if q not in off and q.split("[")[0] not in off]
        if not P: return [f"{x} is missing"],seen,{},links
        Q=[(q,i,b) for q in P for i,b in enumerate(S.bodies(q) or [])]
        if not Q: return [f"{x}: its mesh is not closed"],seen,{},links
        if at is None: at=[q for q in Q if q[:2] in known] or Q; back.append((None,at)); continue
        j=chain[n-1]; w=chain[n-2]
        if j=="inside": seen+=1; links.append((w,j,x,0.)); back.append((j,Q)); at=Q; continue
        if j.startswith("board "):
            seen+=1; B=[b for q in S.names(j[6:]) if q not in off and q.split("[")[0] not in off for b in S.bodies(q) or []]; on=[]
            for y,Y in((w,at),(x,Q)):
                D=[(min([gap(q[2],b) for b in B]+[1.]),q) for q in Y]; g=min(d for d,_ in D); on.append([q for d,q in D if d<=GAP])
                if g>GAP: bad.append(f"OPEN: {y} does not stand on {j[6:]}, {far(g)}")
            if bad: return bad,seen,{},links
            links.append((w,j,x,0.)); back[-1]=(back[-1][0],on[0]); back.append((j,on[1])); at=on[1]; continue
        G=[(gap(a[2],b[2]),a,b) for a in at for b in Q]; g=min(q[0] for q in G); links.append((w,j,x,g))
        if g>GAP: return [f"OPEN between {w} and {x} ({j}): {far(g)}"],seen,{},links
        at=list({b[:2]:b for v,a,b in G if v<=GAP}.values()); back.append((j,at))
    last=back[-1][1]; keep={q[:2]:q[2] for q in last}                                            # and back again: only bodies on a way right through
    for (j,_),(_,L0) in zip(back[::-1],back[::-1][1:]):
        last=L0 if j=="inside" or j.startswith("board ") else [a for a in L0 if any(gap(a[2],b[2])<=GAP for b in last)]; keep.update({q[:2]:q[2] for q in last})
    return bad,seen,keep,links
def judge(S,N,off=(),v=False,shorts=True,Q=None):
    off=set(off); E=[]; own={}; O=collections.OrderedDict(); seen=links=todo=0
    E+=[f"net '{q}' stands there twice" for q,c in collections.Counter(n["name"] for n in N["nets"]).items() if c>1]
    for n in N["nets"]:
        if n.get("todo"): todo+=1; E.append(f"{n['name']}: chain not written yet ({n.get('owner','nobody')}): {n['todo']}")
        if not n.get("chain"): continue
        have={}; bad=[]
        for c in [n["chain"]]+n.get("branch",[]):
            if len(c)%2==0: bad.append("a chain must begin and end with a piece"); continue
            if have and not any(k[0] in S.names(c[0]) for k in have): bad.append(f"branch starts at {c[0]}, which is not in the net before it"); continue
            b,s,k,l=walk(S,c,have,off); bad+=b; seen+=s; links+=sum(not(q[1]=="inside" or q[1].startswith("board ")) for q in l); have.update(k)
            if v: [print(f"   {n['name']}: {x} -{j}- {y}  {g:.3f}") for x,j,y,g in l]
        O[n["name"]]=bad; E+=[f"{n['name']}: {b}" for b in bad]; own[n["name"]]=have
    if shorts:
        same={frozenset((n["name"],q)) for n in N["nets"] for q in n.get("same",[])}; at=collections.defaultdict(set); pair=lambda a,b: a!=b and frozenset((a,b)) not in same; short=set()
        for a,h in own.items():
            for k in h: at[k].add(a)
        for k,A in at.items(): A=sorted(A); short|={f"{a} and {b} both run through {k[0]}" for i,a in enumerate(A) for b in A[i+1:] if pair(a,b)}
        bare=list({k:(k,b) for h in own.values() for k,b in h.items() if not COVER.match(S.mat(k[0]))}.values()); X=np.array([b.bounding_box() for _,b in bare]).reshape(-1,6)
        def touch(b,me=-1): q=b.bounding_box(); return [bare[j][0] for j in np.flatnonzero(((X[:,:3]<=np.array(q[3:])+GAP)&(X[:,3:]>=np.array(q[:3])-GAP)).all(1)) if j!=me and gap(b,bare[j][1],.1)<=GAP]
        for i,(k,b) in enumerate(bare):
            for q in touch(b,i):
                if q>k: short|={f"{x} ({k[0]}) touches {y} ({q[0]})" for x in at[k] for y in at[q] if pair(x,y)}
        no=re.compile(N.get("not_judged_as_bridge","^$"))
        for kind in S.K:
            if not METAL.search(S.K[kind]["mat"]) or no.search(kind) or kind in off: continue
            for a in S.pieces(kind):
                if a in off: continue
                for i,b in enumerate(S.bodies(a) or []):
                    if (a,i) in at: continue
                    W={x:k[0] for k in touch(b) for x in at[k]}; Y=sorted(W); short|={f"{a} joins {x} ({W[x]}) with {y} ({W[y]})" for m,x in enumerate(Y) for y in Y[m+1:] if pair(x,y)}
        E+=["SHORT: "+s for s in sorted(short)]
    W=dict(polar_rows=0,polar_wait=[],polar_said=[])
    if Q is not None: e,w,q=polar(S,Q,own); E+=e; W=dict(polar_rows=len(Q.get("parts",[])),polar_wait=w,polar_said=q)
    return E,O,dict(nets=len(N["nets"]),joints_judged=links,taken_as_said=seen,todo=todo,**W)
def polar(S,Q,own):
    """rows: {"name","owner","part":"boards/cap_can" (one row for all its pieces),"covers":[more kinds of the same part, * allowed],"plus":{"piece":"boards/cap_wire" or a list, one for each part,"at":[x,y,z] in the part's own frame, where a piece has several bodies},
    "minus":{..},"goes":[["net of plus","net of minus"], one pair for each part; a piece instead of a net: the terminal must touch it],"mark":{"piece":"boards/cap_stripe","shows":"minus"} or a sentence,"wrong":"what a reversed one does"}. plus and minus may be a sentence in a row with "said" """
    import fnmatch
    E=[]; wait=[]; said=[]; rows=Q.get("parts",[]); fits=lambda k,L: any(fnmatch.fnmatchcase(k,p) for p in L); mine=[p for r in rows for p in [r.get("part","")]+r.get("covers",[])]
    need=re.compile(Q.get("needs","$^"),re.I); no=re.compile(Q.get("never","$^"),re.I)
    for k,p in S.K.items():
        n=p.get("name",""); 
        if need.search(n) and not no.search(n) and p["mat"]!="ceramic" and not fits(k,mine) and not fits(k,Q.get("without",{})): E.append(f"POLARITY: {k} ({n}) has a plus and a minus by its name, and no row in polarity.json says which")
    for r in rows:
        w=r.get("name","?"); part=r.get("part"); bad=lambda t: E.append(f"POLARITY: {w}: {t}")
        if part not in S.K: bad(f"{part} is no kind"); continue
        if not r.get("wrong"): bad("what does a reversed one do? ('wrong')")
        if r.get("said"): said.append(w)
        if r.get("todo"): wait.append(f"{w}: which way round not finished ({r.get('owner','nobody')}): {r['todo']}")
        for n in range(len(S.K[part]["T"])):
            t=S.K[part]["T"][n]; t=np.eye(3,4) if t is None else np.array(t,float).reshape(3,4); me=f"{part}[{n}]"; X={}
            for q in("plus","minus"):
                d=r.get(q)
                if isinstance(d,str) and r.get("said"): continue
                if not isinstance(d,dict): bad(f"{q} is not named"); break
                a=d["piece"][n] if isinstance(d.get("piece"),list) else str(d.get("piece")); a=a if a.endswith("]") else f"{a}[{n}]"; B=[((a,i),b) for i,b in enumerate(S.bodies(a) or [])] if S.names(a)==[a] else []
                if not B: bad(f"{q} of {me}: {a} is no closed piece"); continue
                if "at" in d:
                    c=m3.Manifold.sphere(.01,8).translate((t[:,:3]@np.array(d["at"],float)+t[:,3]).tolist()); g,b=min(((0. if (c^b).volume()>0 else float(c.min_gap(b,9.)),(k,b)) for k,b in B),key=lambda z:z[0])
                    if g>.2: bad(f"{q} of {me}: nothing of {a} at that point, {far(g)}"); continue
                    B=[b]
                X[q]=B
            m=r.get("mark")
            if isinstance(m,dict) and len(X)==2:
                a=m["piece"] if m["piece"].endswith("]") else f"{m['piece']}[{n}]"; M=S.bodies(a) if S.names(a)==[a] else None; o={"plus":"minus","minus":"plus"}.get(m.get("shows"))
                if not M or not o:
                    if not r.get("todo"): bad(f"{me}: its mark {a} is not drawn or shows neither plus nor minus")
                else:
                    D={q:min(gap(x,b,20.) for x in M for _,b in X[q]) for q in X}
                    if D[m["shows"]]>=D[o]: bad(f"{me}: the mark for {m['shows']} stands at its {o} end")
            elif not m and not r.get("todo"): bad(f"{me}: how does one see which way round it goes? ('mark')")
            if r.get("said"): continue
            goes=(r.get("goes") or [])
            if len(goes)!=len(S.K[part]["T"]): bad(f"{len(goes)} pairs of nets for {len(S.K[part]['T'])} parts") if n==0 else 0; continue
            if goes[n][0]==goes[n][1]: bad(f"{me}: plus and minus go to the same place"); continue
            on=lambda q,to: any(k in own.get(to,{}) for k,_ in X[q]) if to in own or not PATH.match(to) else any(gap(b,c)<=GAP for _,b in X[q] for y in S.names(to) for c in S.bodies(y) or [])
            for q,to,other in(("plus",*goes[n]),("minus",*goes[n][::-1])):
                if q not in X: continue
                if on(q,other): bad(f"REVERSED: {me}, its {q} lies on '{other}'")
                elif not on(q,to) and not r.get("todo"): bad(f"{me}: its {q} is not on '{to}'")
    return E,wait,said
class Fake(Solids):
    def __init__(s,D): s.K={k:dict(mat=m,name=k,T=[None]*len(b)) for k,(m,b) in D.items()}; s.B={f"{k}[{i}]":q.decompose() for k,(m,b) in D.items() for i,q in enumerate(b)}
def test():
    bx=lambda x0,x1,y=0,z=0,w=1,h=1: m3.Manifold.cube([x1-x0,w,h]).translate([x0,y,z]); wrong=0
    base=lambda **k: {**{"t/pin":("brass",[bx(0,5),bx(20,25)]),"t/wire":("cable_red",[bx(5,20)]),"t/pin2":("brass",[bx(0,5,3),bx(20,25,3)]),"t/wire2":("cable_black",[bx(5,20,3)]),"t/screw":("steel",[bx(0,2,8)]),"t/pcb":("pcb",[bx(24,40,0,-.5,1,.5)]),"t/pad":("copper_bar",[bx(30,31)])},**{"t/"+a:b for a,b in k.items()}}
    def net(n=0,j=0,**k):
        N=dict(nets=[dict(name="plus",chain=["t/pin[0]","crimped","t/wire","crimped","t/pin[1]"],**k),dict(name="minus",chain=["t/pin2[0]","crimped","t/wire2","crimped","t/pin2[1]"])]); return N
    def case(what,D,N,want,off=()):
        nonlocal wrong; E=judge(Fake(D),N,off)[0]; ok=(not E) if want is None else any(want in e for e in E); wrong+=not ok; print("ok   " if ok else "WRONG",what,"->",E[:2] or "passes")
    bridge=[bx(1,2,.5,1,3,1)]
    case("two whole circuits",base(),net(),None)
    case("a lead that ends 1 mm short",base(wire=("cable_red",[bx(5,19)])),net(),"OPEN")
    case("a lead that ends 0.05 mm short",base(wire=("cable_red",[bx(5,19.95)])),net(),"OPEN")
    case("a wire cut in two, one piece on the list",base(wire=("cable_red",[bx(5,11)+bx(13,20)])),net(),"OPEN")
    case("a contact left out",base(),net(),"missing",["t/pin[1]"])
    case("a contact that was never drawn",base(pin=("brass",[bx(0,5)])),net(),"no piece")
    case("contacts of two nets touch",base(pin2=("brass",[bx(0,5,1),bx(20,25,3)]),wire2=("cable_black",[bx(5,20,1,0,3)])),net(),"SHORT")
    case("a loose screw bridges two nets",base(screw=("steel",bridge)),net(),"joins")
    case("the same in plastic",base(screw=("plastic_black",bridge)),net(),None)
    case("two nets that are one by design",base(screw=("steel",bridge)),net(same=["minus"]),None)
    n=net(); n["nets"][0]["chain"][1]="somehow"; case("a joint nobody knows",base(),n,"no joint")
    n=net(); n["nets"][1]["chain"]=["t/pin[0]"]; case("one piece in two nets",base(),n,"SHORT")
    n=net(); n["nets"][0]["chain"]+=["board t/pcb","t/pad"]; case("on through a board",base(),n,None); case("a part that stands off its board",base(pad=("copper_bar",[bx(30,31,0,3)])),n,"does not stand on")
    n=net(todo="the rest"); case("a half written chain is still judged",base(wire=("cable_red",[bx(5,19)])),n,"OPEN")
    n=net(branch=[["t/pin2[0]","crimped","t/wire2"]]); case("a branch that starts elsewhere",base(),n,"not in the net")
    n=net(); n["nets"].append(dict(name="later",owner="loom",todo="after the cable")); case("a chain nobody has written",base(),n,"not written yet")
    def cap(what,D,want,turn=False,Q=None,**k):
        """a capacitor whose first leg (y 0) is its plus. The can's frame turns with it: a turned one brings its minus leg to the plus wire"""
        nonlocal wrong; S=Fake({**base(),**D}); S.K["t/can"]["name"]="Capacitor"; T=np.array([[-1,0,0,18.4],[0,-1,0,3.],[0,0,1,0.]]) if turn else None; S.K["t/can"]["T"]=[None if T is None else T.ravel().tolist()]
        n=net(); q=dict(needs="capacitor|diode",parts=[dict(name="can",owner="me",part="t/can",covers=["t/legs","t/stripe"],plus=dict(piece="t/legs",at=[9.2,.5,2.]),minus=dict(piece="t/legs",at=[9.2,2.5,2.]),goes=[["plus","minus"]],mark=dict(piece="t/stripe",shows="minus"),wrong="bursts",**k)]) if Q is None else Q
        n["nets"][0]["chain"]=["t/pin[0]","crimped","t/wire","soldered","t/legs"]; n["nets"][1]["chain"]=["t/pin2[0]","crimped","t/wire2","soldered","t/legs"]
        E=judge(S,n,Q=q)[0]; ok=(not E) if want is None else any(want in e for e in E); wrong+=not ok; print("ok   " if ok else "WRONG",what,"->",E[:2] or "passes")
    legs=bx(9,9.4,.2,1,.6,2)+bx(9,9.4,2.2,1,.6,2); C=lambda y: {"t/can":("plastic_black",[bx(8,12,-1,3,5,4)]),"t/legs":("nickel",[legs]),"t/stripe":("label",[bx(8,12,y,3,.1,4)]),"t/wire2":("cable_black",[bx(5,20,2.2,0,1.8,1)]),"t/pin2":("brass",[bx(0,5,3),bx(20,25,3)])}
    cap("a capacitor the right way round",C(4.05),None)
    cap("the same can put in turned: reversed",C(-1.15),"REVERSED",True)
    cap("turned, while the ways to its nets still wait",C(-1.15),"REVERSED",True,todo="later")
    cap("minus stripe printed at the plus end",C(-1.15),"mark for minus")
    cap("a capacitor nobody wrote a row for",C(4.05),"no row",Q=dict(needs="capacitor",parts=[]))
    cap("the same, named as a part without polarity",C(4.05),None,Q=dict(needs="capacitor",parts=[],without={"t/can":"two-way"}))
    print("wrong:",wrong); return wrong
def near(S,X):
    for x in X:
        for p in S.names(x) or [print(x,"is no piece")]*0:
            for i,b in enumerate(S.bodies(p) or []):
                print(p,f"body {i}",[round(q,1) for q in b.bounding_box()],S.mat(p)); out=[]
                for k in S.K:
                    if not re.search(METAL.pattern+"|^cable_|pcb",S.K[k]["mat"]): continue
                    for q in S.pieces(k):
                        if q!=p: g=min([gap(b,c,.6) for c in S.bodies(q) or []]+[9.]); g<.6 and out.append((round(g,3),q))
                print("     ","  ".join(f"{q} {g:g}" for g,q in sorted(out)))
def main():
    a=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument("-v",action="store_true"); a.add_argument("--off",nargs="+",default=[]); a.add_argument("--near",nargs="+"); a.add_argument("--test",action="store_true"); a.add_argument("--gate",action="store_true"); a.add_argument("--order",default=R+"/order"); a.add_argument("--mesh"); a.add_argument("--module",nargs="+"); a.add_argument("--json"); z=a.parse_args()
    if z.test: sys.exit(bool(test()))
    S=Solids(mesh=z.mesh)
    if z.near: return near(S,z.near)
    N=json.load(open(z.order+"/nets.json"))
    if z.module: N["nets"]=[n for n in N["nets"] if n.get("owner") in z.module]
    if z.off:
        a,b=(judge(S,N,o,shorts=False)[1] for o in((),z.off)); print("without",", ".join(z.off)); [print("  now open:",n["name"],"|",n.get("dies","")) for n in N["nets"] if b.get(n["name"]) and not a.get(n["name"])]; return
    f=z.order+"/polarity.json"; Q=json.load(open(f)) if os.path.exists(f) and not z.module else None
    E,O,T=judge(S,N,(),z.v,Q=Q); [print("REFUSED",e) for e in E]
    print(f"{T['nets']} nets, {T['joints_judged']} joints judged on the solids, {T['taken_as_said']} inside boards or bought parts taken as said, {T['todo']} chains not written; {len(E)} refusals")
    said=[f"{n['name']}: {c[i-1]} to {c[i+1]} ({c[i]})" for n in N["nets"] for c in ([n["chain"]] if n.get("chain") else [])+n.get("branch",[]) for i in range(1,len(c),2) if c[i]=="inside" or c[i].startswith("board ")]
    if Q is not None:
        print(f"which way round: {T['polar_rows']} kinds of part with plus and minus, {len(T['polar_wait'])} wait, {len(T['polar_said'])} only said: {'; '.join(T['polar_said'])}"); [print("WAITS",q) for q in T["polar_wait"]]
    print("Said, not seen:"); [print("  ",q) for q in said]
    if z.gate: bad=[e for e in E if "chain not written yet" not in e]; print("GATE",f"SHUT: {len(bad)} breaks or shorts" if bad else f"OPEN: no break and no short in what is written; {T['todo']} rows still wait, so the leg is not closed" if T["todo"] else "OPEN", f"| which way round: {len(T['polar_wait'])} of {T['polar_rows']} kinds wait"); sys.exit(bool(bad))
    if z.json: json.dump(dict(refused=E,said=said,**T),open(z.json,"w"),indent=1)
    E+=T["polar_wait"]; print("CLOSED" if not E else "NOT CLOSED"); sys.exit(bool(E))
if __name__=="__main__": main()
