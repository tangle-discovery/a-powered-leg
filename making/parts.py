"""Writes parts.csv, the list of every kind of piece in the leg (v2/). Nothing is typed in here.
python making/parts.py                 from the files as they lie here
python making/parts.py --at HEAD       from a commit: the way the list in the repository is made
python making/parts.py --check [--at HEAD]   says whether parts.csv (of that commit) is what these files give; ends with 1 if not
After new solids or records are committed, run it with --at HEAD and commit parts.csv.
Where each column comes from:
  id, name, count, material    v2/out/<section>.json, written by the drawing script; a kind without a packed mesh in v2/mesh is counted
  bought_or_made               order/<section>.json: what "supply" says, or "bought" if the first step of "made" says so; else making/makers.json. "with": it comes with the kind in comes_with and is not ordered by itself. Empty: nobody says
  maker, maker_number, link    1. order/<section>.json, "supply": {"as": "bought", "maker": "..", "number": "..", "link": ".."}  2. for parts on our own boards the netlists v2/circuits/*.json, found through place_*.json  3. making/makers.json
  comes_with, maker_note       making/makers.json, and the netlist's word on whether a number's sheet was opened. Three answers are no gap: "any maker to this standard" (number: standard and size), "any shop, to our drawing", "no maker chosen" (the note says what decides the choice)
making/makers.json: {"section/kind": {"as": bought|made|with, "of": the kind it comes with, "maker", "number", "link", "why"}}. A * in the key stands for any text, the longest key that fits is taken, and a * in "of" becomes the same text. The record wins; where the two say made and bought, or two numbers, it is printed as a contradiction. "with" makes "bought" more exact and contradicts nothing. A key that fits no kind, or a kind that comes with none, ends the program with 1.
  how                          order/<section>.json, "made"
  size_is, size_note, size_link    order/<section>.json, "size": published, computed or assumed
  mass_g_each, mass_g, mass_by     analysis/leg2/mass.py: volume x density, or a printed weight, with its word for it
  source, commit               the list the row was taken from and the last commit that changed it; "+" if the file here differs from that commit
An empty field is a thing we do not know. They are counted at the end. No price is given. Nothing has been built or bought."""
import sys,os,io,csv,json,re,zipfile,argparse,subprocess,collections,fnmatch
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); COL="id name count material bought_or_made maker maker_number link comes_with maker_note how size_is size_note size_link mass_g_each mass_g mass_by source commit".split()
def git(*a): r=subprocess.run(["git","-C",R,*a],capture_output=True); return r.stdout if r.returncode==0 else None
ANSWER=("any maker to this standard","any shop, to our drawing","no maker chosen")
# package in v2/circuits/place_*.json -> the kind that stands for the bought part; None: copper only, or a part listed under its own kind
KIND=dict(boards=dict(fet="q_b",xtal="x_b",beep="bz_b",ff4="ff_b",charge=None,fuse=None,link=None,tp5=None,tp2=None),battery=dict(fet="fet",shunt="shunt",r1206="precharge_res",ptc="precharge_ptc",ts30="monitor_chip",qfn32="micro",jst10="jst_header",ntc="ntc_header",flx="flex_socket",dome=None,pad1=None,charge=None,tp5=None))
def circuits(read,ids):
    """{section/kind: maker, number, link, note} of the parts on our own boards, from the netlists; and what does not fit"""
    G=collections.defaultdict(list); bad=[]
    for b,net,sec in(("main","main","boards"),("node","node","boards"),("power","node","boards"),("pack","pack","battery")):
        N={p["ref"]:p for p in json.loads(read(f"v2/circuits/{net}.json"))["parts"]}
        for ref,v in json.loads(read(f"v2/circuits/place_{b}.json"))["parts"].items():
            k=v[0]; t=KIND[sec]; i=t[k] if k in t else next((q for q in(f"p_{k}_b",f"{k}_b",f"part_{k}") if f"{sec}/{q}" in ids),"")
            d=[x.split("[")[0] for x in N.get(ref,{}).get("drawn",[]) if x.split("[")[0] in ids] if i else []; i=d[0].split("/")[1] if d else i      # the netlist names the piece itself
            if i=="": bad.append(f"{b} {ref}: package {k} has no kind in {sec}")
            elif i and ref in N: G[f"{sec}/{i}"].append((b if b!="power" else "power",ref,N[ref]))
    out={}
    for i,q in G.items():
        by=collections.OrderedDict()
        for b,r,p in q: by.setdefault((p.get("maker") or "",p.get("number") or p.get("value") or ""),[]).append((b,r,p))
        name=lambda w:", ".join(f"{b} "+" ".join(r for c,r,_ in w if c==b) for b in dict.fromkeys(c for c,_,_ in w))
        M=list(dict.fromkeys(m or ANSWER[2] for m,_ in by)); L=dict.fromkeys(l for w in by.values() for l in [(w[0][2].get("rated") or {}).get("link")] if l); shut=[n for (m,n),w in by.items() if m and not (w[0][2].get("rated") or {}).get("link")]
        out[i]=dict(maker="; ".join(M),number="; ".join((f"{m} " if m and len(M)>1 else "")+f"{n or 'no value'} ({name(w)})" for (m,n),w in by.items()),link=" ".join(L),why="; ".join(x for x in("without a maker: value, size and rating in v2/circuits decide" if ANSWER[2] in M else "","sheet not opened: "+", ".join(shut) if shut else "") if x),refs=len(q))
    return out,bad
def makers(read,ids):
    """{section/kind: entry} from making/makers.json; and what does not fit"""
    J=json.loads(read("making/makers.json") or b"{}"); out={}; bad=[]; fit=collections.Counter()
    for i in ids:
        c=[k for k in J if k==i or "*" in k and fnmatch.fnmatchcase(i,k)]; fit.update(c)
        if c: k=i if i in c else max(c,key=len); e=out[i]=dict(J[k]); star=re.fullmatch(re.escape(k).replace(r"\*","(.*)"),i)
        if c and "*" in (e.get("of") or ""): e["of"]=e["of"].replace("*",star[1])
    bad+=[f"making/makers.json: {k} fits no kind of the leg" for k in J if not fit[k]]; bad+=[f"making/makers.json: {i} comes with {e.get('of')!r}, which is no kind of the leg or comes with another itself" for i,e in out.items() if e.get("as")=="with" and (e.get("of") not in ids or out.get(e["of"],{}).get("as")=="with")]
    return out,bad
def rows(at=None):
    def read(f):
        if at: return git("show",f"{at}:{f}")
        return open(f"{R}/{f}","rb").read() if os.path.exists(f"{R}/{f}") else None
    sys.path.insert(0,R+"/analysis/leg2"); import leg,mass
    def load(m): return json.loads(read(f"v2/out/{m}.json"))["parts"],None,json.loads(read(f"order/{m}.json") or b"{}").get("kinds",{})      # weights need volumes only, no mesh
    leg.load=load; leg._mod.cache_clear(); leg.parts.cache_clear(); W={(q["module"],q["id"]):q for q in mass.weigh()}; out=[]; nomesh=[]
    ids={f"{m}/{p['id']}" for m in leg.MODULES for p in load(m)[0]}; CI,b1=circuits(read,ids); MK,b2=makers(read,ids); dead=b1+b2; clash=[]
    for m in leg.MODULES:
        P,_,K=load(m); src=f"v2/out/{m}.json"; com=(git("log","-1","--format=%h","--abbrev=7",at or "HEAD","--",src) or b"").decode().strip()
        if not at and git("show","HEAD:"+src)!=read(src): com+="+"
        z=read(f"v2/mesh/{m}.npz"); have=set(zipfile.ZipFile(io.BytesIO(z)).namelist()) if z else set()
        for p in P:
            i=p["id"]; k=K.get(i,{}); s=k.get("supply") or {}; z_=k.get("size") or {}; made=k.get("made") or []; w=W[m,i]; n=len(p["T"]); how=w["by"]+(f", density {mass.D[p['mat']][1]}" if w["by"]=="volume x density" else "")
            if i+":v.npy" not in have: nomesh.append(f"{m}/{i}")
            key=f"{m}/{i}"; e=MK.get(key,{}); c=CI.get(key,{}); said=s.get("as") or ("bought" if made and re.match(r"bought\b",made[0]) else ""); as_=said or e.get("as") or ""
            if said!="made" and e.get("as")=="with": as_="with"
            if c and c["refs"]!=n: dead.append(f"{key}: {n} pieces are drawn, the netlists place {c['refs']}")
            if said and e.get("as") and (said=="made")!=(e["as"]=="made"): clash.append(f"{key}: the record says {said}, making/makers.json says {e['as']}")
            src_=[q for q in(s,c,e) if q.get("maker")]; b_=src_[0] if src_ and as_=="bought" else {}
            if s.get("maker") and e.get("maker") and (s["maker"],s.get("number"))!=(e["maker"],e.get("number")): clash.append(f"{key}: the record names {s['maker']} {s.get('number')}, making/makers.json {e['maker']} {e.get('number')}")
            if s.get("number") and c and s["number"] not in c["number"]: clash.append(f"{key}: the record says {s['number']}, the netlist {c['number']}")
            if c and e.get("maker"): clash.append(f"{key}: stands in the netlists and in making/makers.json")
            out.append(dict(id=f"{m}/{i}",name=p["name"],count=n,material=p["mat"],bought_or_made=as_,maker=b_.get("maker") or "",maker_number=b_.get("number") or "",link=b_.get("link") or "",comes_with=e.get("of","") if as_=="with" else "",maker_note=e.get("why","") if b_ is e or as_=="with" else b_.get("why") or "",
                how="; ".join(made),size_is=z_.get("from") or "",size_note=z_.get("note") or "",size_link=z_.get("link") or "",mass_g_each=f"{w['g']:.4g}",mass_g=f"{w['g']*n:.4g}",mass_by=how,source=src,commit=com))
    return out,nomesh,dead,clash
def text(r): f=io.StringIO(); w=csv.DictWriter(f,COL,lineterminator="\n"); w.writeheader(); w.writerows(r); return f.getvalue()
def main():
    A=argparse.ArgumentParser(); A.add_argument("--at"); A.add_argument("--check",action="store_true"); a=A.parse_args()
    if a.at and git("status","--porcelain","--","analysis/leg2/mass.py","analysis/leg2/leg.py","analysis/leg2/densities.json","v2/layout.py"): print("note: mass.py, leg.py, densities.json or layout.py differ here from the commit; the weights are reckoned with what lies here")
    r,nomesh,dead,clash=rows(a.at); new=text(r); f=R+"/parts.csv"; bad=0
    if a.check:
        old={q["id"]:q for q in csv.DictReader(io.StringIO((git('show',a.at+':parts.csv') or b'').decode() if a.at else open(f).read()))}; now={q["id"]:{k:str(v) for k,v in q.items()} for q in r}; d=[f"{i}: "+("is no kind of the leg" if i not in now else "is missing" if i not in old else ", ".join(f"{c} {old[i].get(c)!r}, now {now[i][c]!r}"[:90] for c in COL if old[i].get(c)!=now[i][c])) for i in sorted(set(old)|set(now)) if old.get(i)!=now.get(i)]
        [print("  "+q) for q in d[:30]]; print(f"parts.csv is not what the files give: {len(d)} rows differ" if d else "ok  parts.csv is what the files give"); bad=bool(d)
    else:
        with open(f+".new","w") as h: h.write(new)
        os.replace(f+".new",f)
    C=collections.Counter(q["bought_or_made"] or "not said" for q in r); b=[q for q in r if q["bought_or_made"]=="bought"]; A=collections.Counter(q["maker"] if q["maker"] in ANSWER else "says nothing" if not q["maker"] else "some have a maker, some none" if ANSWER[2] in q["maker"] else "a maker and his number" for q in b)
    print(f"{len(r)} kinds, {sum(q['count'] for q in r)} pieces, {sum(float(q['mass_g']) for q in r)/1000:.2f} kg"); print("kinds: "+", ".join(f"{n} {k}" for k,n in C.most_common())); print("the bought ones: "+", ".join(f"{n} {k}" for k,n in A.most_common()))
    [print("  "+q) for q in clash[:40]]; [print("  "+q) for q in dead[:40]]
    print(f"NOT KNOWN: {C['not said']} kinds nobody calls bought or made; {A['says nothing']} bought ones that say nothing of a maker; {len(clash)} contradictions; {sum(not q['how'] for q in r)} without how; {sum(q['size_is']=='assumed' for q in r)} sizes assumed; {sum('assumed' in q['mass_by'] for q in r)} weights on an assumed density; {len(nomesh)} without a packed mesh{': '+', '.join(nomesh[:6]) if nomesh else ''}")
    if dead: print(f"making/makers.json, the netlists and the leg do not fit together: {len(dead)} places"); bad=1
    return bad
if __name__=="__main__": sys.exit(main())
