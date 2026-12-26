"""Do solids, parts list, weights, order, pictures, page and walker speak of one and the same leg?   python making/one_commit.py [--page FOLDER]
Asks the last commit, not the files as they lie here. A thing is "of the same leg" if it names the commit it was made for, and nothing it is made from has changed between that commit and the last one.
It is not enough that nothing complains: a thing that names no commit counts as not the same. Ends with 0 only if all seven are the same.
  solids      every kind of v2/out has its mesh in v2/mesh with the same volume, and neither is older than the scripts that draw it (with every script of v2/ these take in)
              nor than the neighbours' solids they read. A section that was drawn again and came out the same has a row in v2/drawn.json, {"knee": "commit"}: rebuild.sh writes
              such rows to said/drawn.json
  parts list  parts.csv is what making/parts.py makes of the committed solids and records
  weights     analysis/leg2/mass.json: "solids_of_commit"; the records count too, a bought part's weight stands there
  order       order/proof.json: "commit", judged by the present order/prove.py, and proven
  pictures    renders/pictures.json: {"hero.jpg": {"commit": ".."}, ..}, one row for each picture that lies in renders/ or that the README shows
  page        the page as built names its commits in page/site/data/made.json: "commit", of the leg it shows, and "page", of its own code (page/site is not in git: --page says where)
  walker      walker/src/legdata.js: the commit of each file it read
Not seen: whether a picture really shows what its row says; the person in the pictures; whether the walker's networks were trained on these weights (walker/README.md)."""
import sys,os,io,re,ast,json,subprocess,argparse,collections,hashlib
import numpy as np
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode=True
from rebuild import NEEDS      # which neighbours' solids a section reads while it is drawn
def git(*a,raw=False): r=subprocess.run(["git","-C",R,*a],capture_output=True); return (r.stdout if raw else r.stdout.decode(errors="replace").strip()) if r.returncode==0 else None
AT="HEAD"; SHAPES=["v2/out","v2/mesh","v2/layout.py"]
def read(f): b=git("show",f"{AT}:{f}",raw=True); return b
def js(f): b=read(f); return None if b is None else json.loads(b)
def moved(c,paths):
    """what has changed in these paths between commit c and now; None: there is no such commit"""
    c=str(c or "").rstrip("+"); q=git("diff","--name-only",c,AT,"--",*paths) if re.fullmatch("[0-9a-f]{6,40}",c) else None; return None if q is None else [x for x in q.split("\n") if x]
def since(what,c,paths):
    if not c: return [f"{what} names no commit"]
    if str(c).endswith("+"): return [f"{what} was made from files that were in no commit ({c})"]
    m=moved(c,paths); return [f"{what} names {c}, which is no commit here"] if m is None else [f"{what} is of {c}; changed since: "+", ".join(m[:8])+(f" and {len(m)-8} more" if len(m)>8 else "")] if m else []
def records(): return [f"order/{q}" for q in (git("ls-tree","--name-only",AT+":order") or "").split("\n") if q.endswith(".json") and not q.startswith(("proof","mistakes","service","nets","polarity"))]
def scripts(m):
    """v2/<m>.py and every script of v2/ and analysis/leg2/ it takes in, directly or through another. Not counted: slot (waits), keep (its drawer), sizes and check (look at what was drawn), socket (kit.py means Python's own)"""
    out=[]; left=[m]
    while left:
        n=left.pop(); f=next((q for q in(f"v2/{n}.py",f"analysis/leg2/{n}.py") if read(q) is not None),f"v2/{n}.py"); b=read(f)
        if b is None or f in out: continue
        out.append(f)
        for n in ast.walk(ast.parse(b)): left+=[q for q in([a.name for a in n.names] if isinstance(n,ast.Import) else [n.module] if isinstance(n,ast.ImportFrom) and n.module else []) if q not in("slot","keep","sizes","check","socket")]
    return out
def when(*p): v=git("log","-1","--format=%ct",AT,"--",*p); return int(v) if v else 0
def solids():
    bad=[]; n=0
    for f in (git("ls-tree","--name-only",AT,"v2/out/") or "").split("\n"):
        if not f.endswith(".json"): continue
        m=os.path.basename(f)[:-5]; b=read(f"v2/mesh/{m}.npz"); Z=np.load(io.BytesIO(b)) if b else {}; lost=[]; other=[]
        for p in js(f)["parts"]:
            i=p["id"]; n+=len(p["T"])
            if i+":v" not in Z: lost.append(i); continue
            V=Z[i+":v"].astype(float)/(1000. if Z[i+":v"].dtype.kind=="i" else 1.); F=Z[i+":f"].astype(int); a,b_,c=((V-V.mean(0))[F[:,k]] for k in range(3)); v=abs(np.einsum("ij,ij->",a,np.cross(b_,c))/6); w=p.get("vol_mm3") or 0
            if abs(v-w)>.12*w+.05: other.append(i)      # a coarse mesh of a thin wire holds up to 12 % less, as in order/prove.py
        if lost: bad.append(f"{m}: in the list but without a mesh: {', '.join(lost[:6])}"+(f" and {len(lost)-6} more" if len(lost)>6 else ""))
        if other: bad.append(f"{m}: mesh and list hold another volume (over 12 %): {', '.join(other[:6])}"+(f" and {len(other)-6} more" if len(other)>6 else ""))
        code=scripts(m); near=[g for q in NEEDS.get(m,[]) for g in(f"v2/out/{q}.json",f"v2/mesh/{q}.npz")]; again=(js("v2/drawn.json") or {}).get(m)
        if again and moved(again,[*code,*near,f,f"v2/mesh/{m}.npz"])==[]: continue
        s=git("log","-1","--format=%h",AT,"--",f"v2/{m}.py"); drawn=when(f,f"v2/mesh/{m}.npz")
        if when(f"v2/{m}.py")>drawn: bad.append(f"{m}: v2/{m}.py was changed in {s}, after its solids were last committed")
        late=[q for q in [*code[1:],*near] if when(q)>drawn]
        if late: bad.append(f"{m}: not drawn again since {', '.join(sorted(set(late)))} changed")
    return bad,f"{n} pieces"
def parts():
    if read("parts.csv") is None: return ["there is no parts.csv"],""
    r=subprocess.run([sys.executable,R+"/making/parts.py","--check","--at",AT],capture_output=True,text=True); t=[q for q in (r.stdout+r.stderr).strip().split("\n") if q]; return ([f"making/parts.py --check: {q.strip()[:200]}" for q in t[:3]+t[-1:]] if r.returncode else []),f"{read('parts.csv').count(10)-1} rows"
def weights():
    d=js("analysis/leg2/mass.json"); return (["there is no mass.json"],"") if d is None else (since("mass.json",d.get("solids_of_commit"),[*SHAPES,*records(),"analysis/leg2/mass.py","analysis/leg2/leg.py","analysis/leg2/densities.json"]),f"{d.get('total_g',0)/1000:.2f} kg")
def order():
    d=js("order/proof.json")
    if d is None: return ["there is no proof.json"],""
    bad=since("proof.json",d.get("commit"),[*SHAPES,*records(),"v2/leaves.json"]); h=hashlib.sha256(read("order/prove.py")).hexdigest()[:12]
    if d.get("program")!=h: bad.append(f"it was judged by another version of order/prove.py ({d.get('program')}, now {h})")
    if not d.get("whole_leg") or not d.get("equals_v2_out"): bad.append("it does not speak of the whole leg")
    return bad+([] if d.get("proven") else ["and it says NOT PROVEN"]),""
def pictures():
    d=js("renders/pictures.json") or {}; shown=sorted(set(re.findall(r"renders/([\w-]+\.(?:jpg|png))",(read("README.md") or b"").decode())+["hero.jpg","leg.jpg","open.jpg","apart.jpg"]+[os.path.basename(q) for q in (git("ls-tree","--name-only",AT,"renders/") or "").split("\n") if q.endswith((".jpg",".png",".webp"))])); bad=[]
    for p in shown:
        if read("renders/"+p) is None: bad.append(f"{p} is not there"); continue
        c=(d.get(p) or {}).get("commit"); q=since(p,c,[*SHAPES,"renders/materials.json"]); bad+=q if c else [f"{p} names no commit; it was last changed in {git('log','-1','--format=%h, %cd','--date=format:%d %B %H:%M',AT,'--','renders/'+p)}"]
    return bad,f"{len(shown)} pictures"
def page(folder):
    f=folder+"/data/made.json"
    if not os.path.isdir(folder): return ["there is no built page here"],""
    if not os.path.exists(f): return ["the built page names no commit (page/site/data/made.json)"],""
    d=json.load(open(f)); return since("the page",d.get("commit"),[*SHAPES,"order",":!order/proof.json",":!order/*.md",":!order/*.py",":!order/*.sh",":!order/tests","renders/materials.json"])+since("the page's own code",d.get("page"),["page/ui","page/build","page/build.mjs","person/person.glb","walker/src","making/limits.json"]),""
def walker():
    t=(read("walker/src/legdata.js") or b"").decode(); L=re.findall(r'"([\w./-]+)":\s*\{\s*"commit":\s*"([0-9a-f]+)"',t); return ([] if L else ["legdata.js names no commits"])+[q for f,c in L for q in since(f"legdata.js, {f},",c,[f])],f"{len(L)} sources"
def main():
    A=argparse.ArgumentParser(); A.add_argument("--page",default=R+"/page/site"); a=A.parse_args(); no=0; print("the leg at commit",git("rev-parse","--short",AT)); 
    if git("status","--porcelain","--",*SHAPES,"order"): print("(files lie here that are in no commit; they are not looked at)")
    for n,f in(("solids",solids),("parts list",parts),("weights",weights),("order",order),("pictures",pictures),("page",lambda:page(a.page)),("walker",walker)):
        bad,more=f(); no+=bool(bad); print(f"{'same ' if not bad else 'OTHER'} {n}"+(f" ({more})" if more else "")); [print("       "+q) for q in bad]
    print("ONE LEG: all seven are of the same commit" if not no else f"NOT ONE LEG: {no} of 7 are not of this commit"); return 1 if no else 0
if __name__=="__main__": sys.exit(main())
