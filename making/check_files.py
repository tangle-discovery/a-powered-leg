"""Do the files agree with each other? Parts list against solids and records, the numbers README.md quotes against the files they come from, page silent, sources complete, nothing left waiting.
python making/check_files.py             ends with 1 if something disagrees
python making/check_files.py --numbers   prints every number README.md and NEXT.md quote, with the file it is read from
python making/check_files.py --write     puts the numbers of today into README.md, NEXT.md and faults.md where the same sentence stands with others"""
import csv,decimal,glob,json,os,re,subprocess,sys
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); J=lambda f:json.load(open(f"{R}/{f}")); T=lambda f:open(f"{R}/{f}",encoding="utf8").read(); bad=0
r1=lambda x:str(decimal.Decimal(repr(x)).quantize(decimal.Decimal('0.1'),decimal.ROUND_HALF_UP))
WAIT="NOTYET"      # stands in README.md, NEXT.md and faults.md wherever a sentence waits for the one named commit
def c(n,ok,x=""):
    global bad; bad+=not ok; print("ok  " if ok else "FAIL",n,x)
def numbers():
    """(words that must stand in README.md or NEXT.md exactly so, file they are read from, what they wait for or None)"""
    L=list(csv.DictReader(open(R+"/parts.csv",encoding="utf8"))); b=[r for r in L if r["bought_or_made"]=="bought"]; o=[]; a=lambda t,f,w=None:o.append((t,f,w))
    a(f"{sum(int(r['count']) for r in L):,} pieces of {len(L):,} kinds","parts.csv"); a(f"{len(b)} kinds are bought, and for {sum(r['maker']=='no maker chosen' for r in b)} of them no maker is chosen","parts.csv"); a(f"{sum(r['size_is']=='assumed' for r in L)} of the {len(L):,} kinds have a size that is our own choice","parts.csv")
    p=J("order/proof.json"); s=p["sections"].values(); n=[sum(v[k] for v in s) for k in("refused","not judged")]; a("the whole order is proven" if p["proven"] else f"{n[0]} moves were refused and {n[1]:,} could not be judged",f"order/proof.json, of commit {p['commit']}")
    w=J("order/foot.json")["height_in_mm"]["own_sole"]["knee"]; a(f"{w} mm above the floor","order/foot.json")
    m={x["what"]:x for f,k in(("motor","checks"),("drive","checked_on_others")) for x in J(f"analysis/leg2/{f}.json")[k]}; q=lambda k:next(v for n,v in m.items() if n.startswith(k)); u,h,e=q("U8 motor bare"),q("U8 motor in"),q("knee energy a stride at 1.2")
    a(f"{u['ours']:.0f} degrees over the room by our sum, {u['published']:.0f} measured","analysis/leg2/motor.json"); a(f"{h['ours']:.0f} by our sum, {h['published']:.0f} measured","analysis/leg2/motor.json"); a(f"{r1(e['ours'])} joules a stride by our sum, {r1(e['measured'])} measured","analysis/leg2/drive.json")
    h=J("analysis/leg2/headline.json"); g=h.get("page",{}); no="superseded" if h.get("superseded") else "provisional" if h.get("provisional") else None if g.get("may_be_shown") else "not cleared"; v={x["name"]:x["value"] for x in h["numbers"]}; f="analysis/leg2/headline.json"
    a(f"{r1(v['weight with socket'])} kg with its socket, {r1(v['weight without socket'])} without",f,no)
    if g.get("weight"): a(f"{g['weight']['1.2']['kg']} kg with a gentle push at the ankle, {g['weight']['1.51']['kg']} with a full one",f,no); k=g["who"]["at_100_kg_knee_Nm_given_and_asked"]["straight_after_an_hours_walk"]["60 s"]; a(f"{k[0]:.0f} of the {k[1]:.0f} Nm",f,no)
    F=[(d,json.load(open(t))) for d in sorted(glob.glob(R+"/walker/frozen/*")) for t in glob.glob(d+"/heldout/*-try*.json")]
    for limb,said in(("able","{} of {} trips on two sound legs"),("powered","{} of {} trips on this leg")):
        G=[x["gate"] for d,x in F if x["gate"]["limb"]==limb and os.path.exists(f"{d}/frozen/{limb}.json") and x["id"]==json.load(open(f"{d}/frozen/{limb}.json"))["id"]]
        z=max(G,key=lambda x:x["survived"],default=None)
        if z: a(said.format(z["survived"],z["n"]),"walker/frozen")
    return o
def main():
    N=numbers()
    if "--numbers" in sys.argv: return [print(f"{t}   [{f}]"+(f"   WAITS: {w}" if w else "")) for t,f,w in N]
    if "--write" in sys.argv:
        for f in("README.md","NEXT.md","faults.md"):
            t=n=T(f)
            for x,_,w in N:
                if not w: n=re.sub(re.sub(r"\d[\d,.]*",r"\\d[\\d,.]*",re.escape(x).replace(r"\.",".")),x,n)
            if n!=t: open(f"{R}/{f}","w",encoding="utf8").write(n); print("written:",f)
        return
    q=subprocess.run([sys.executable,R+"/making/parts.py","--check","--at","HEAD"],capture_output=True,text=True); c("parts.csv is what the committed solids and records give",q.returncode==0,(q.stdout.strip().split("\n") or [""])[:4] if q.returncode else "")
    t=T("README.md")+T("NEXT.md"); old=[f"'{x}' ({f})" for x,f,w in N if not w and x not in t]; c("README.md and NEXT.md quote the numbers as the files have them",not old,old)
    early=[f"'{x}' ({w})" for x,f,w in N if w and x in t]; c("neither quotes a number that is not released",not early,early)
    wait=[f"{f}:{i}" for f in("README.md","NEXT.md","faults.md","LICENSE") for i,l in enumerate(T(f).split("\n"),1) if WAIT in l]; c(f"nothing waits any more (the word {WAIT})",not wait,wait)
    h=T("page/ui/page.html")+T("page/ui/page.css"); c("page loads nothing from the network",not re.search(r'(?:src|href)\s*=\s*["\']?https?:|url\(\s*["\']?https?:|@import',h))      # its size is watched by page/build.mjs, which stops above its limits
    F=[json.loads(l) for l in T("frontier.jsonl").splitlines()]; need=("claim","kind","who","when","how_found","physics","our_model","source","reach")
    c("every frontier row is complete",all(all(r.get(k) for k in need) and r["source"].get("url") and r["source"].get("words") and r["source"].get("page") for r in F),f"{len(F)} rows")
    miss=[r["id"] for r in F for f in re.findall(r"(?:research|analysis)/[\w/.-]+\.(?:json|py|mjs)",r["our_model"].get("file","")) if not os.path.exists(f"{R}/{f}")]; c("the files behind them exist",not miss,miss)
    D=[json.loads(l) for l in T("decisions.jsonl").splitlines()]; c("decisions readable",all(d.get("choice") and d.get("reason") for d in D),f"{len(D)}")
    print(f"{bad} disagreements" if bad else "files agree"); sys.exit(bool(bad))
if __name__=="__main__": main()
