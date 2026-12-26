"""Our boards' circuits: one netlist for each board in v2/circuits/<board>.json; this checks it and draws the diagram from that same file. Nothing here is built or measured.
python v2/circuit.py            check every board, write v2/circuits/<board>.svg, print what fails and what is open      python v2/circuit.py drive -v   one board, with every remark      python v2/circuit.py --test   planted faults
A board's file: "copies" [{"name","board": the drawn bare board}], "ground" [nets], "nets" {net: {"V": [lowest, highest], "usual", "A", "why"}} (nets not named there are signals inside "signal_V"),
"parts" [{"ref","block","does","value","maker","number","package","at":[x, y, turn, side] on the board,"fitted", "pins":[[pin, function, net or null]], "rated":{"across" V over the part,"V":{function: V},"A","W","standoff","at": sheet|number|memory,"link"},"sees":{"V","W","why"}, "drawn":[piece for each copy], "to_draw": in the circuit, not in the drawing yet, "nc" why pins stay open}],
"sockets" [{"ref","pin","pieces":[..],"rows":[row of order/nets.json for each copy],"todo"}], "open" [what was never thought through], "missing" [parts the circuit needs and nobody has drawn]. A board may be "partial": then a part without pins is counted as open and does not fail.
FAIL: tracks of two nets that touch or stand nearer than 0.085 mm (exact shapes, v2/track.py check), a pin whose track is missing and nobody says so, a fitted part that is not drawn, a drawn part that is in no list, a pin on no net and not said to be open, a net with one pin only, a supply pin of a chip without a capacitor to ground on its net, a rating under what the net carries, a socket whose piece is not in the row of order/nets.json it names. OPEN: a rating nobody knows, everything in "open" and "missing".
Not seen: whether the circuit works, heat, noise, and whether a maker's published circuit is right."""
import sys,json,os,re,collections,html
import numpy as np
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); DIR=ROOT+"/v2/circuits"
SUP=re.compile(r"^(V(CC|DD|DDA|BAT|M|IN|IO|S|REF\+?|DRAIN)|PVIN|AVDD|DVDD_IN|VCC_2|VDD_\d)(_\d)?$"); NEAR=8.
num=lambda t: (lambda m: float(m[1])*{"p":1e-12,"n":1e-9,"u":1e-6,"m":1e-3,"":1.,"k":1e3,"M":1e6}[m[2]] if m else None)(re.match(r"^\s*([\d.]+)\s*([pnumkM]?)",t or ""))
def pieces(mods=("boards","battery")):
    O={}
    for m in mods:
        for p in json.load(open(f"{ROOT}/v2/out/{m}.json"))["parts"]: O[m+"/"+p["id"]]=dict(name=p["name"],T=[np.array(t,float).reshape(3,4) for t in p["T"]])
    return O
def check(c,O,rows,name=""):
    """returns fails, opens, remarks"""
    F=[]; Q=[]; R=[]; parts=c["parts"]; fit=[p for p in parts if p.get("fitted",True)]; part=c.get("partial"); G=set(c["ground"]); lo,hi=c["signal_V"]; V=lambda n:c["nets"].get(n,{}).get("V",[lo,hi]); on=collections.defaultdict(list)
    refs=[p["ref"] for p in parts]; F+=[f"{r} stands twice in the list" for r,k in collections.Counter(refs).items() if k>1]
    # drawn and listed
    used=set()
    for p in fit:
        if p.get("copper") or p.get("to_draw"): continue
        got=[]
        for n,cp in enumerate(c["copies"]):
            if p.get("drawn"): k=p["drawn"][n] if n<len(p["drawn"]) else None; m=re.match(r"(.*)\[(\d+)\]$",k or ""); hit=[k] if m and m[1] in O and int(m[2])<len(O[m[1]]["T"]) else []
            else:
                B=O[cp["board"].split("[")[0]]["T"][int(cp["board"].split("[")[1][:-1])]; x,y=p["at"][:2]; mp=f"({p.get('number') or p.get('value')})"; hit=[f"{k}[{i}]" for k,q in O.items() if k.startswith(c["drawn"]) and mp in q["name"] for i,t in enumerate(q["T"]) if np.hypot(*(lambda d:(B[:,0]@d,B[:,1]@d))(t[:,3]-(B[:,:3]@[x,y,0]+B[:,3])))<.03]
            if not hit: F.append(f"{p['ref']} ({p.get('number') or p.get('value')}) is in the list of the {cp['name']} board and not drawn")
            used|=set(hit)
    for k,q in O.items():
        if c.get("drawn") and k.startswith(c["drawn"]) and re.search(r"\([^()]*(\([^()]*\)[^()]*)*\)$",q["name"]): F+=[f"{k}[{i}] ({q['name'][:60]}) is drawn and in no list" for i in range(len(q["T"])) if f"{k}[{i}]" not in used]
    new=[p["ref"] for p in fit if p.get("to_draw")]; Q+=[f"{len(new)} parts of the list are not drawn yet: {' '.join(new)}"] if new else []
    # pins
    for p in fit:
        if not p.get("pins"):
            (Q if part else F).append(f"{p['ref']} ({p['does']}): no pin is given a net"); continue
        for n,fn,net in p["pins"]:
            if net is None:
                w=p.get("nc"); w=w.get(fn) if isinstance(w,dict) else w
                if not w: (R if c.get("maker") else F).append(f"{p['ref']} pin {n} {fn}: on no net"+(", left open by the maker" if c.get("maker") else ""))
            else: on[net].append((p,n,fn))
    sock={(s["ref"],str(s["pin"])) for s in c.get("sockets",[])}; out={net for p in parts for n,fn,net in p.get("pins",[]) if (p["ref"],str(n)) in sock}; un={net for p in parts if not p.get("fitted",True) for _,_,net in p.get("pins",[])}
    for net,L in on.items():
        if len(L)<2 and net not in out: (R if net in un else F).append(f"net {net} has one pin only, {L[0][0]['ref']} {L[0][2]}"+(": the other end is an empty place or pad" if net in un else ""))
    # supplies
    for p in fit:
        if p["ref"][0]!="U" or p["block"].startswith("not used"): continue
        for net in {n for _,fn,n in p.get("pins",[]) if n and SUP.match(fn) and n not in G}:
            K=[q for q,_,_ in on[net] if q["ref"][0]=="C" and {n for _,_,n in q["pins"]}&G]
            if not K: F.append(f"{p['ref']} is fed from {net} and that net has no capacitor to ground"); continue
            if p.get("at") and all(q.get("at") for q in K):
                d,q=min((float(np.hypot(p["at"][0]-q["at"][0],p["at"][1]-q["at"][1])),q["ref"]) for q in K); (Q if d>NEAR else R).append(f"{p['ref']} on {net}: nearest capacitor {q}, {d:.1f} mm from middle to middle, {len(K)} on the net")
    # ratings
    unk=collections.defaultdict(list)
    for p in fit:
        r=p.get("rated"); s=p.get("sees",{}); N=[n for _,_,n in p.get("pins",[]) if n]; U=set(N)
        if p.get("copper") or p["ref"][0] in "JM" or not N: continue
        amps=[c["nets"][n]["A"] for n in U if n in c["nets"] and "A" in c["nets"][n]]; across=s.get("V"); src=f"[{(r or {}).get('at','?')}]"
        if across is None and len(U)>1: across=max(max(V(a)[1]-V(b)[0],0) for a in U for b in U if a!=b)
        if r:
            if "across" in r and across>r["across"]: F.append(f"{p['ref']} ({p['number']}) is made for {r['across']} V {src} and sees {across:g}")
            for fn,v in r.get("V",{}).items():
                for _,f,n in p["pins"]:
                    if f==fn and n and V(n)[1]>v: F.append(f"{p['ref']} pin {fn} stands {v} V {src}, its net {n} reaches {V(n)[1]:g}")
            if "standoff" in r:
                u=max((c["nets"].get(n,{}).get("usual",0) for n in U),default=0)
                if u>r["standoff"]: F.append(f"{p['ref']} begins to conduct at {r['standoff']} V, the net stands at {u}")
            if "A" in r and amps and max(amps)>r["A"]: F.append(f"{p['ref']} is made for {r['A']} A {src}, the net carries {max(amps)}")
            if "W" in r and s.get("W",0)>r["W"]: R.append(f"{p['ref']} takes {r['W']} W steadily {src} and sees {s['W']} for a moment: {s['why']}")
            R.append(f"{p['ref']} rating {src}")
        elif p["ref"][0] in "CDQU" and p["ref"][1:2].isdigit() and not p["block"].startswith("not used"): unk[p.get("number") or p.get("value")].append((p["ref"],across if p["ref"][0]=="C" and across is not None else 0))
    for k,L in unk.items(): Q.append(f"rating not known: {k}, {len(L)} of them ({', '.join(a for a,_ in L[:4])}{' ..' if len(L)>4 else ''})"+(f": buy for more than {max(b for _,b in L):g} V" if max(b for _,b in L) else ""))
    # sockets against order/nets.json
    ref={p["ref"]:p for p in parts}; seen=set()
    for s in c.get("sockets",[]):
        p=ref.get(s["ref"]); w=f"{s['ref']} pin {s['pin']}"
        net=None if not p else next((n for a,_,n in p["pins"] if str(a)==str(s["pin"])),None)
        if not net: F.append(f"socket {w} is on no net of this board"); continue
        for i,cp in enumerate(c["copies"]):
            row=s["rows"][i]; pc=(s.get("pieces") or [None]*9)[i]
            if row is None: Q.append(f"{cp['name']} {w} ({net}): no row in order/nets.json, {s.get('todo','')}"); continue
            m_=re.match(r"(.*), wire \d+ of (\d+)$",row); all_=m_ and f"{m_[1]}, {m_[2]} wires"
            if row not in rows and all_ in rows and rows[all_].get("todo"): seen.add(pc); Q.append(f"{cp['name']} {w} ({net}): the wires of '{all_}' have no rows of their own yet: {rows[all_]['todo'][:60]}"); continue      # one row stands for them all and says what it waits for; order/nets.py refuses it until then
            if row not in rows: F.append(f"{cp['name']} {w}: order/nets.json has no row '{row}'"); continue
            t=json.dumps(rows[row])
            if pc: seen.add(pc)
            if pc and f'"{pc}"' not in t: F.append(f"{cp['name']} {w} ({net}): {pc} is not in the row '{row}'")
            elif not pc: Q.append(f"{cp['name']} {w} ({net}): row '{row}' does not reach this board yet: {s.get('todo','')}")
    # one row, one net
    m=collections.defaultdict(set)
    for s in c.get("sockets",[]):
        net=next((n for a,_,n in (ref.get(s["ref"]) or {"pins":[]})["pins"] if str(a)==str(s["pin"])),None)
        for i,r in enumerate(s["rows"]): m[r,i].add(net)
    F+=[f"the row '{r}' would join {sorted(map(str,v))}" for (r,i),v in m.items() if r and len(v)>1]
    return F,Q+["open: "+t for t in c.get("open",[])]+["missing: "+t for t in c.get("missing",[])],R
# ---------------------------------------------------------------- the diagram: every part once, each pin with the name of its net; equal names are joined
def draw(c,f):
    W=1560; esc=lambda t:html.escape(str(t)); o=[]; tx=lambda x,y,t,cl="",a="start": o.append(f'<text x="{x:.0f}" y="{y:.0f}" text-anchor="{a}" class="{cl}">{esc(t)}</text>'); ln=lambda *p: o.append('<path d="M'+" L".join(f"{x:.1f} {y:.1f}" for x,y in p)+'"/>')
    blocks=collections.OrderedDict((k,[]) for k in c.get("order",[]))
    for p in c["parts"]: blocks.setdefault(p["block"],[]).append(p)
    y=92; x0=30
    for b,L in blocks.items():
        if not L: continue
        L=[p for p in L if any(n for _,_,n in p["pins"]) or p.get("fitted",True)]; big=[p for p in L if len(p["pins"])>3 or len({n for _,_,n in p["pins"]})>2]; g=collections.OrderedDict()
        for p in L:
            if p in big: continue
            N=[n for _,_,n in p["pins"]]; g.setdefault((p["ref"][0],p.get("value"),p.get("number"),tuple(sorted(map(str,N))),p.get("fitted",True)),[]).append(p)
        o.append(f'<path class="rule" d="M{x0} {y} H{W-30}"/>'); tx(x0,y+20,b,"block"); y+=36; cx=x0; rowh=0
        for p in big:
            pins=collections.OrderedDict()
            for n,fn,net in p["pins"]: pins.setdefault((re.sub(r"^P\$","",fn) if fn!=n else n,net),[]).append(n)
            k=list(pins.items()); half=(len(k)+1)//2; h=half*15+34; w=430
            if cx+w>W-20: cx=x0; y+=rowh+14; rowh=0
            o.append(f'<rect x="{cx+120}" y="{y}" width="190" height="{h+11*((len(re.findall(r".{1,40}(?: |$)",p["does"])) or 1)-1)}" class="{"" if p.get("fitted",True) else "out"}"/>'); tx(cx+215,y+14,f"{p['ref']}  {p.get('number') or p.get('value') or ''}","ref","middle"); T=re.findall(r".{1,40}(?:\s|$)",p["does"]); [tx(cx+215,y+26+11*q,l.strip(),"does","middle") for q,l in enumerate(T)]; y+=11*(len(T)-1)
            for i,((fn,net),ns) in enumerate(k):
                r=i>=half; yy=y+40+(i-half*r)*15; xa=cx+(310 if r else 120); s=1 if r else -1; ln((xa,yy-3),(xa+s*14,yy-3)); tx(xa+s*17,yy,net or "open","net" if net else "open","start" if r else "end"); tx(xa-s*5,yy,f"{fn}"+(f" ×{len(ns)}" if len(ns)>1 else ""),"pin","end" if r else "start")
            y-=11*(len(T)-1); rowh=max(rowh,h+11*(len(T)-1)); cx+=w
        if big: y+=rowh+16
        cx=x0; w=250
        for (k,_,_,_,fit),ps in g.items():
            p=ps[0]; N=[n for _,_,n in p["pins"]]
            if cx+w>W-20: cx=x0; y+=48
            if not N and not fit: continue
            m=cx+118; o.append(f'<g class="{"" if fit or p.get("copper") else "out"}">'); a=N[0] if N else None; e=next((q for q in N[1:] if q!=a),N[-1] if len(N)>1 else None)
            pad=not fit and not re.match(r"[A-Z]{1,2}\d+$",ps[0]["ref"].replace("\\","")) or not fit and "PAD" in (p.get("package") or "")
            if p.get("copper"): ln((m-24,y+14),(m+24,y+14))
            elif pad: ln((m-24,y+14),(m-5,y+14)); o.append(f'<circle cx="{m}" cy="{y+14}" r="5" fill="none" stroke="#98a1ad"/>'); ln((m+5,y+14),(m+24,y+14)) if len(N)>1 else 0
            elif k=="C": ln((m-24,y+14),(m-3,y+14)); ln((m-3,y+5),(m-3,y+23)); ln((m+3,y+5),(m+3,y+23)); ln((m+3,y+14),(m+24,y+14))
            elif k=="D": 
                fa=[(fn,n) for _,fn,n in p["pins"]]; an=next((n for q,n in fa if q.startswith("A")),a); ka=next((n for q,n in fa if q.startswith(("K","C"))),e); a,e=(an,ka) if len(N)>1 else (a,e); ln((m-24,y+14),(m-7,y+14)); ln((m-7,y+6),(m-7,y+22),(m+7,y+14),(m-7,y+6)); ln((m+7,y+6),(m+7,y+22)); ln((m+7,y+14),(m+24,y+14))
            elif k=="L": ln((m-24,y+14),(m-14,y+14)); o.append(f'<path d="M{m-14} {y+14} q4 -11 7 0 q4 -11 7 0 q4 -11 7 0 q4 -11 7 0"/>'); ln((m+14,y+14),(m+24,y+14))
            else: ln((m-24,y+14),(m-13,y+14)); o.append(f'<rect x="{m-13}" y="{y+8}" width="26" height="12"/>'); ln((m+13,y+14),(m+24,y+14))
            tx(m-27,y+18,a or "open","net","end"); tx(m+27,y+18,e or ("open" if len(N)>1 else ""),"net")
            rs=ps[0]["ref"] if len(ps)==1 else f"{len(ps)} × ({ps[0]['ref']} to {ps[-1]['ref']})" if len(ps)>4 else ", ".join(q["ref"] for q in ps); tx(m,y+1,rs.replace("\\",""),"ref","middle"); tx(m,y+34,("copper bridge" if p.get("copper") else "pad or hole" if pad else (p.get("number") if k in "DL" else None) or p.get("value") or p.get("number") or "")[:26]+("" if fit else ("" if p.get("copper") or pad else ", not fitted")),"does","middle"); o.append("</g>"); cx+=w
        y+=60
    if c.get("loads"):
        o.append(f'<path class="rule" d="M{x0} {y} H{W-30}"/>'); tx(x0,y+20,"what the supplies carry","block"); y+=38
        for L in c["loads"]: [tx(x0+q,y,t,"note") for q,t in zip((0,70,330,560),L)]; y+=16
        y+=10
    if c.get("open") or c.get("missing"):
        o.append(f'<path class="rule" d="M{x0} {y} H{W-30}"/>'); tx(x0,y+20,"open","block"); y+=38
        for t in c.get("missing",[])+c.get("open",[]):
            for i,l in enumerate(re.findall(r".{1,205}(?:\s|$)",t)): tx(x0+(0 if i==0 else 12),y,l.strip(),"note"); y+=15
            y+=4
    st="text{font:11px Helvetica,Arial,sans-serif;fill:#1c2430}path,rect{fill:none;stroke:#1c2430;stroke-width:1.2}.rule{stroke:#b9c0c9;stroke-width:1}.block{font-size:15px;font-weight:700}.ref{font-weight:700}.does,.pin{font-size:9.5px;fill:#55606e}.net{font-size:10.5px;fill:#0b4f8a}.open{fill:#a33}.out path,.out rect,rect.out{stroke-dasharray:3 3;stroke:#98a1ad}.note{font-size:12px}.title{font-size:20px;font-weight:700}"
    open(f,"w").write(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {y+20:.0f}" width="{W}" height="{y+20:.0f}"><style>{st}</style><rect width="100%" height="100%" style="fill:#fff;stroke:none"/><text x="30" y="36" class="title">{esc(c["board"])}</text><text x="30" y="56">{esc(c.get("state",""))}</text><text x="30" y="72" class="does">{esc(c.get("source",""))}  Lines with the same name are joined. Dashed: not fitted. Drawn by v2/circuit.py from the netlist it checks.</text>'+"\n".join(o)+"</svg>\n")
def test():
    import copy
    O=pieces(); rows={r["name"]:r for r in json.load(open(ROOT+"/order/nets.json"))["nets"]}; c0=json.load(open(DIR+"/drive.json")); base=check(c0,O,rows)[0]; bad=0
    def t(what,want,f):
        nonlocal bad; c=copy.deepcopy(c0); f({p["ref"]:p for p in c["parts"]},c); E=[e for e in check(c,O,rows)[0] if e not in base]; ok=any(want in e for e in E); bad+=not ok; print("ok   " if ok else "WRONG",what,"->",E[:1])
    def s(k,v): return lambda P,c: P[k[0]].__setitem__(k[1],v)
    def pin(r,i,n): return lambda P,c: P[r]["pins"][i].__setitem__(2,n)
    t("a listed part that is not drawn","not drawn",s(("C31","number"),"XX")); t("a drawn part in no list","in no list",lambda P,c:c["parts"].remove(P["C31"])); t("a pin on a net of its own","one pin only",pin("R25",1,"NOWHERE")); t("a chip fed without a capacitor","no capacitor",lambda P,c:[q.__setitem__(2,"V9") for r in("U4",) for q in P[r]["pins"] if q[2]=="+5V"])
    t("a 25 V capacitor on the battery","made for 25",lambda P,c:P["C47"].__setitem__("rated",dict(across=25,at="number"))); t("two phases exchanged at the hole","is not in the row",lambda P,c:c["sockets"][0].__setitem__("pieces",["boards/big_solder[2]","boards/big_solder[7]"])); t("a row that does not exist","has no row",lambda P,c:c["sockets"][0].__setitem__("rows",["x","y"])); t("more current than the switch bears","is made for 120 A",lambda P,c:c["nets"]["SHA"].__setitem__("A",150))
    print("wrong:",bad); return bad
def drawn(c,b):
    """which solid stands for which part of our own boards: v2/drawn-boards.json, written by v2/boards.py"""
    f=DIR+"/../drawn-boards.json"; D=json.load(open(f)) if os.path.exists(f) else {}; D={**D.get(b,{}),**(D.get("power",{}) if b=="node" else {})}
    for p in c["parts"]:
        if p["ref"] in D: p["drawn"]=[D[p["ref"]]]; p.pop("to_draw",None)
    if b=="pack":      # v2/battery.py draws the small parts package by package, in the order of the placement
        Q=json.load(open(DIR+"/place_pack.json"))["parts"]; n={}; R={p["ref"]:p for p in c["parts"]}
        for r,q in Q.items():
            if q[0] in("r0402","c0402","c0603","r0805","c1206","sod","sot3") and r in R and not R[r].get("drawn"): R[r]["drawn"]=[f"battery/part_{q[0]}[{n.setdefault(q[0],0)}]"]; n[q[0]]+=1; R[r].pop("to_draw",None)
def tracks(b):
    """the copper as v2/track.py laid it, looked at afresh on its exact shapes: two nets that touch, a pin on no copper of its net"""
    F=[]; Q=[]
    for t in dict(main=["main"],node=["node","power"],pack=["pack"]).get(b,[]):
        if not os.path.exists(f"{DIR}/track_{t}.json"): Q.append(f"{t}: no tracks are laid yet"); continue
        import track; o=json.load(open(f"{DIR}/track_{t}.json")); bad,loose,low=track.copper(t,o)
        F+=[f"{t} board, copper of two nets {d} mm apart, layer {l}: {n}, {x}, and {m}, {y}" for d,n,x,m,y,l in bad]+[f"{t} board, {r} pin {p} ({n}) hangs on no copper of its net" for n,r,p in loose]
        Q+=[f"{t} board, {r} pin {p} ({n}): no way found for its track" for n,r,p in o["no_way"]]
    return F,Q
def main():
    a=sys.argv[1:]
    if "--test" in a: sys.exit(bool(test()))
    v="-v" in a; names=[q for q in a if q[0]!="-"] or sorted(f[:-5] for f in os.listdir(DIR) if f.endswith(".json") and not f.startswith(("place_","track_"))); O=pieces(); rows={r["name"]:r for r in json.load(open(ROOT+"/order/nets.json"))["nets"]}; n=0
    for b in names:
        c=json.load(open(f"{DIR}/{b}.json")); drawn(c,b); F,Q,R=check(c,O,rows); f,q=tracks(b); F+=f; Q+=q; draw(c,f"{DIR}/{b}.svg"); n+=len(F); fit=[p for p in c["parts"] if p.get("fitted",True)]
        print(f"{b}: {len(c['copies'])} x {len(fit)} parts, {len({x[2] for p in fit for x in p['pins'] if x[2]})} nets: {len(F)} fail, {len(Q)} open"); [print("  FAIL",q) for q in F]; [print("  OPEN",q) for q in Q]
        if v: [print("  ",q) for q in R]
    sys.exit(bool(n))
if __name__=="__main__": main()
