"""order/farm.sh --record RUN [RUN ..]     writes order/proof.json and the end of order/PROOF.md (below its marker) from sealed runs of one commit
With --try first it writes nothing, takes runs of only some sections too, and says whether all could be read: for the small run before the whole one.
Refuses runs that are not sealed, not of a commit, not of the whole leg, quick, of different files, or in which one of the three parts is missing. It copies the verdict, it makes none."""
import sys,json,re,os,hashlib,collections,time
H=os.path.dirname(os.path.abspath(__file__)); PARTS=("steps","bend","loose"); TRY=False; read=lambda f:open(f).read()
def stop(t): sys.exit("NOTHING WRITTEN: "+t)
def part(R):
    """the parts a run holds, each checked against the seal"""
    for q in("commit","sent.sha","judged.sha","results.sha"): os.path.exists(f"{R}/{q}") or stop(f"{R} has no {q}: not a sealed run of a commit")
    if read(R+"/sent.sha")!=read(R+"/judged.sha"): stop(f"{R}: what was judged is not what was sent")
    if not os.path.exists(R+"/mods") or read(R+"/mods").strip() and not TRY: stop(f"{R} judged only some sections, or was a quick run")
    S=dict(l.split("  ")[::-1] for l in read(R+"/results.sha").strip().split("\n")); out={}
    for w in PARTS:
        if not os.path.exists(f"{R}/{w}.json"): continue
        for q in("txt","json","code"):
            if S.get(f"{w}.{q}")!=hashlib.sha256(open(f"{R}/{w}.{q}","rb").read()).hexdigest(): stop(f"{R}: {w}.{q} is not as the job wrote it")
        J=json.loads(read(f"{R}/{w}.json")); T=read(f"{R}/{w}.txt").rstrip().split("\n"); v=T[-1]
        if J.get("quick") or J["modules"]!="all" and not TRY or not v.startswith({"loose":"no verdict asked for"}.get(w,("PROVEN","NOT PROVEN"))): stop(f"{R}: {w} ended with '{v[:80]}'")
        if w!="loose" and (v.startswith("PROVEN")!=bool(J["proven"]) or read(f"{R}/{w}.code").strip()!=("0" if J["proven"] else "1")): stop(f"{R}: {w}: last line, code and json disagree")
        out[w]=(J,[l for l in T if not re.match(r"\s+(job_|at_rest)",l)])
    return out
def main(runs):
    A={}; C=set(); F=set()
    for R in runs:
        R=R.rstrip("/"); [A.setdefault(w,q) for w,q in part(R).items()]; C.add(read(R+"/commit").strip()); F.add("\n".join(l for l in read(R+"/sent.sha").split("\n") if not l.endswith("/go.sh")))
    if len(C)!=1 or len(F)!=1: stop("the runs are of different commits or judged different files")
    if set(A)!=set(PARTS): stop("missing: "+", ".join(w for w in PARTS if w not in A))
    C=C.pop(); Q,T=A["steps"]; B,BT=A["bend"]; _,L=A["loose"]; st,b=Q["steps"],B["bend"]; ok=bool(Q["proven"] and B["proven"]); P={A[w][0]["program"] for w in PARTS}
    if len(P)!=1: stop("the runs were judged by different versions of order/prove.py")
    if ok and (Q["missing_sections"] or Q["open_points"] or B["open_points"] or st["refusals"] or b["clashes"] or not TRY and not(st["whole_leg"] and st["equals_v2_out"])): stop("a run says PROVEN and names something open: that is a fault of order/prove.py")
    new=dict(about="Moves of the order by section, made by order/prove.py. A drawing: nothing has been built. 'refusals' counts lines of every sort, not moves.",program=P.pop(),commit=C,whole_leg=st["whole_leg"],equals_v2_out=st["equals_v2_out"],proven=ok,missing_sections=Q["missing_sections"],open_points=list(dict.fromkeys(Q["open_points"]+B["open_points"])),sections=st["sections"],bend_clashes=[{k:c[k] for k in("a","b","mm3","joint","at","times")} for c in b["clashes"]])
    at=lambda X,s:next((n for n,l in enumerate(X) if l.startswith(s)),None); i,j=at(T,"moves by section"),at(T,"finished leg"); j=at(T,"all ") if j is None and TRY else j; nj=at(T,"NOT JUDGED, only a reason"); k=at(BT,"Bending,"); f=at(L,"FREE TO MOVE"); D=read(f"{H}/PROOF.md").split("<!-- results -->")[0].rstrip()
    o=["<!-- results -->",f"## Last run: {'PROVEN, for the moves the solids can judge' if ok else 'NOT PROVEN'}","",f"Commit {C}, whole leg, on the shared machine. A drawing: nothing has been built. Written by `order/farm.sh --record` from what `order/prove.py` printed; steps, bend and loose pieces ran side by side.","","### Steps","","```",*T[i:j+1],next(l for l in T if "looks asked" in l),"```","","Counted as proven: `proven` and `way found`. Everything else is not.",""]
    r=collections.defaultdict(lambda:collections.defaultdict(list)); [r[q["section"]][q["sort"]].append((q["step"]+": " if q["step"] else "")+q["text"]) for q in st["refusals"]]
    for M,S in r.items():
        o+=[f"#### {M}: {sum(map(len,S.values()))} refusals",""]
        for s,q in S.items(): o+=[f"{s} ({len(q)})",""]+["- "+x[:300] for x in q[:25]]+([f"- and {len(q)-25} more"] if len(q)>25 else [])+[""]
    if nj is not None:      # whatever could not be judged is named, with its reason
        e=next((n for n in range(nj+1,len(T)) if not T[n].startswith("  ")),len(T)); o+=["### Not judged: every such move, and why","","```",*[l[:400] for l in T[nj:e]],"```",""]
    cl=[f"  {c['mm3']} mm3 at {c['joint']} {c['at']}: {c['a']} | {c['b']} x{c['times']}" for c in b["clashes"]]
    o+=["### Bending","","```",BT[k],*(cl or ["  no strike"]),*[l for l in BT if re.match("MOTION REFUSED|STOP REFUSED|NEEDS|OPEN POINT|BENDS, NOT JUDGED",l)],"```","","### Free to slide or fall out at the end (a list, not a refusal)","","```",*L[f:f+16],"```",""]
    if TRY: print(f"A TRY, nothing written: all three parts of commit {C} could be read, {len(o)} lines would stand in PROOF.md, {len(st['refusals'])} refusals, {len(cl)} strikes; {'PROVEN' if ok else 'NOT PROVEN'}"+("" if st["whole_leg"] else ", and only for some sections: not a proof of the leg")); return 0
    open(H+"/proof.json","w").write(json.dumps(new,indent=1)+"\n"); open(H+"/PROOF.md","w").write(D+"\n\n"+"\n".join(o)); print(f"order/proof.json and order/PROOF.md written: commit {C}, {'PROVEN' if ok else 'NOT PROVEN'}"); return 0
if __name__=="__main__":
    if sys.argv[1:2]==["--try"]: TRY=True; del sys.argv[1]
    if len(sys.argv)<2 or sys.argv[1].startswith("-"): sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
