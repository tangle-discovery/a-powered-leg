"""python final.py published <farm results folder>      the card code's published comparisons, from its job logs into check.json
python final.py result <folder with card_*.json, foam_*.json, release_*.json> <commit> <case> [out folder]      result.json for the leg: one case, its meshes, the other code beside it
python final.py release <the same folder> <commit> <case> <file>     the seven figures the heat sums take, from the second code's meshes, as air_closed.json; "final" only for the case as drawn (N) with every condition below held, else provisional with the reason
Nothing goes into result.json from a run whose flows do not close within 2 percent; such a mesh is left out and named (meshes_left_out). Nothing here has been built or measured."""
import sys,os,json,re,glob; H=os.path.dirname(os.path.abspath(__file__)); RHO,CP,ROOM=1.13,1007.,30.
def published(D):
    rows=lambda *js:[json.loads(l) for j in js for l in open(f"{D}/{j}/log.txt") if l.startswith('{"case"')]; c=json.load(open(H+"/check.json"))
    st={}
    for r in rows("air-step"): st.setdefault(round(r["Re"],-2),[]).append(dict(cells_over_the_step_channel=r["N"],Re=r["Re"],touch_down=r["touch_down"],measured=r["measured"],miss_pct=r["miss"]))
    c["card_step"]=dict(experiment="Armaly and others 1983: air over a step in a channel, where the stream touches down again, in step heights",link="https://ntrs.nasa.gov/citations/19840004346",read="points read by eye from a figure, to 0.15 step heights",worst_miss_on_the_finest_pct=max((v[-1]["miss_pct"] for v in st.values()),key=abs),cases=st)
    c["card_tube"]=dict(experiment="Hallman 1961: water pushed up a warm vertical tube, NASA TN D-1104",link="https://ntrs.nasa.gov/citations/19980235517",passed=False,why="With warm air rising in the tube the card's heat stays below the measured band on every mesh. The card is therefore used only where the fans drive the air.",cases=[dict(cells_across=r["N"],Ra=r["Ra"],Nu=r["Nu"],measured_band=r["measured"],miss_to_the_middle_pct=round(r["miss_to_middle"],1)) for r in rows("air-tube2","air-tube3") if r["Ra"]==200])
    c["card_slot"]=dict(what="number test, not an experiment: settled flow between flat walls lying aslant in the cells; exact f Re 96, Nu 7.541",cases=[dict(cells_across=r["N"],slope=r["slope"],friction_miss_pct=r["miss_f"],heat_miss_pct=r["miss_Nu"]) for r in rows("air-chan7")])
    json.dump(c,open(H+"/check.json","w"),indent=1); print("worst miss against Armaly on the finest mesh",c["card_step"]["worst_miss_on_the_finest_pct"],"%; Hallman passed:",c["card_tube"]["passed"])
def warm():
    """what the second code misses on a published warm tube; stands beside every heat figure"""
    t=[a["miss_to_middle_pct"] for a in json.load(open(H+"/check.json"))["warm_tube"]["meshes"][-1]["along"] if "miss_to_middle_pct" in a]; return "The published warm tube (Hallman 1961) was not passed by the card: 7.1 percent under the middle of the measured band at best. On its finest mesh the second code lies %+.1f to %+.1f percent from that middle."%(min(t),max(t))
def spread(h,y):
    """meshes coarse to fine: the finest value, the change by the last refinement, and Celik's index where the three run one way"""
    from result import converge
    return dict(finest=y[-1],change_by_last_refinement_pct=round(100*(y[-1]/y[-2]-1),1),spread_of_all_pct=round(100*(max(y)-min(y))/abs(y[-1]),1),**({"grid":converge(h,y)} if len(y)>2 else {})) if len(y)>1 and y[-1] and y[-2] else dict(finest=y[-1])
def release(D,rev,case,to):
    """what must hold before the sums may call the air final: the leg as drawn, three meshes, flows that close within 2 %, no more than half a per cent of the cells outside the range between room and wall, a flow that stands still within 3 %, heat given by plate and ankle motor carried out by the air within 3 % and still within 1 %, and the card's flow within 20 % of it"""
    sys.path.insert(0,H+"/../leg2"); R=sorted((json.load(open(f)) for f in glob.glob(D+"/release_*.json")),key=lambda r:-r["cell_mm"]); P=sorted((float(k.split()[0]),v["ribs"]["W_K"]) for k,v in json.load(open(H+"/../leg2/onelayout.json")).items() if isinstance(v,dict) and "Pa" in v and "ribs" in v); g=lambda q:float(__import__("numpy").interp(q,*zip(*P)))*min(1.,q/P[0][0])**.5
    no=[]; case!="N" and no.append(f"case {case}: ideal walls or an ideal closing in it, not the leg as drawn"); len(R)<3 and no.append(f"{len(R)} meshes, three wanted")
    for r in R:
        r["closes"] or no.append(f"{r['cell_mm']} mm: flow {r['off_percent']} % from closing"); r["out_of_range_percent"]>.5 and no.append(f"{r['cell_mm']} mm: {r['out_of_range_percent']} % of the cells outside the possible warmth"); w=max(abs(v["last_quarter_against_the_one_before"]) for v in r["settled"].values()); w>3 and no.append(f"{r['cell_mm']} mm: flow still moving by {w} %"); [no.append(f"{r['cell_mm']} mm: heat of the {k}: what the walls give and what the air carries out differ by {u} %, last round {v} %") for k,(u,v) in r["heat_closes"].items() if u is None or abs(u)>3 or abs(v or 0)>1]
    M={f"{r['cell_mm']:g} mm":dict(total=round(r["at_l_s"],3),share=r["share"],enter=r["enter"],G=round(r["G"],3),s=r["s"],weaker_side=r["weaker_side"],plate_W_K=round(r["plate_W_K_at_this_flow"]*g(1.)/g(r["at_l_s"]),3)) for r in R}; a,b=list(M.values())[-1],list(M.values())[-2] if len(M)>1 else None
    C=[r for r in (json.load(open(f)) for f in glob.glob(D+"/card_*.json")) if all(q["flow"]["closes"] for q in r["cases"].values())]; C=min(C,key=lambda r:r["h"])["cases"] if C else {}; card=round(sum(sum(C[n][q][0] for q in("Q_left","Q_right")) for n in("unlucky curve","quoted curve"))/2,3) if "quoted curve" in C else None
    if card is None: no.append("no mesh of the card closes: the flow has no second opinion")
    elif abs(a["total"]/card-1)>.2: no.append(f"the two codes do not agree on the flow at 150 Pa: OpenFOAM {a['total']} l/s, the card {card}")
    o=dict(state="provisional" if no else "final",note="; ".join(no) or "OpenFOAM on the leg as drawn; what it misses on the published warm tube stands in analysis/air/check.json",commit=rev,case=case,meaning=dict(total="l/s through both fans at the push of 150 Pa each, the middle between the unlucky and the quoted fan",share="of it behind both guards",enter="how much of the plate's rise the air brings into the guards",G="W/K ankle can to the air at this flow",s="share of the plate's rise in the air at the ankle can",weaker_side="share of the guards' air behind the right guard",plate_W_K="W/K stages' plate to the air, laid from the flow solved to 1.0 l/s by the shape of onelayout.json; knee's motor: 0, not used"),meshes=M,last_refinement_changes_pct={k:round(100*(a[k]/b[k]-1),1) for k in a} if b else None,card_flow_l_s_mean_of_unlucky_and_quoted=card,published_miss=warm(),released_by=None if no else f"analysis/air/final.py, commit {rev}, by the conditions written in release()")
    json.dump(o,open(to,"w"),indent=1); print(o["state"],"|",o["note"]); [print(k,v) for k,v in M.items()]; print("last refinement, %:",o["last_refinement_changes_pct"],"| the card's flow",card)
def programs():
    """the commit of these programs, with a + when they were changed since"""
    import subprocess; g=lambda *a:subprocess.run(["git",*a,"--","."],cwd=H,capture_output=True,text=True).stdout.strip(); return g("log","-1","--format=%h")+("+" if [x for x in g("status","--short","-uno").splitlines() if x.endswith((".py",".sh"))] else "")
def result(D,rev,case="N",to=H):
    sys.path.insert(0,H); sys.path.insert(0,H+"/../leg2"); import leg; C=sorted((json.load(open(f)) for f in glob.glob(D+"/card_*.json")),key=lambda r:-r["h"]); F=sorted((json.load(open(f)) for f in glob.glob(D+"/foam_*.json")),key=lambda r:-r["h"]); out={}; bad=[]
    for r in list(C):
        b=[(r["h"],n,q["flow"]["off_percent"]) for n,q in r["cases"].items() if not q["flow"]["closes"]]
        if b: bad+=b; C.remove(r)          # no number of such a mesh is used; it is named
    if bad: print("LEFT OUT, not closing within 2 percent (mesh mm, case, percent off):",bad)
    if not C: print("NO MESH ON THE CARD CLOSES: the flow stands on OpenFOAM alone, without a second opinion")
    print(len(C),"meshes on the card close; OpenFOAM's flow on",len(F),"meshes:",[(x["h"],x["l_s"]["sum"]) for x in F])
    h=[r["h"] for r in C]; Q=["1.0 l/s","unlucky curve","quoted curve"] if C else []
    for n in Q:
        g=lambda k:[r["cases"][n][k][0] for r in C]; o=dict(meshes=[dict(cell_mm=r["h"],cells=r["cells"],flow_l_s=round(r["cases"][n]["Q_left"][0]+r["cases"][n]["Q_right"][0],3),left_l_s=r["cases"][n]["Q_left"][0],pressure_Pa=round((r["cases"][n]["dp_left"][0]+r["cases"][n]["dp_right"][0])/2,1),W_K={a:r["cases"][n][b][0] for a,b in(("plate","plate_W_K"),("ankle_motor","ankle_can_W_K"),("knee_motor","knee_can_W_K"))},closes_to_pct=r["cases"][n]["flow"]["off_percent"]) for r in C])
        m=o["meshes"]; o["mesh_error"]=dict(flow=spread(h,[x["flow_l_s"] for x in m]),pressure=spread(h,[x["pressure_Pa"] for x in m]),**{a:spread(h,[x["W_K"][a] for x in m]) for a in("plate","ankle_motor","knee_motor")}); out[n]=o
    WARM=warm()
    if len(F)<2: print("ONLY",len(F),"meshes of the second code: heat needs two, no heat figure is given"); heat=None
    else:
        k=[q for q in F[0]["heat_W_K"] if all(q in f["heat_W_K"] for f in F)]; f=[x["h"] for x in F]; heat=dict(source="OpenFOAM",cells_hotter_than_the_walls_or_colder_than_the_room_pct=[x["cells_out_of_range_percent"] for x in F],at_l_s=[x["l_s"]["sum"] for x in F],W_K={q:[x["heat_W_K"][q] for x in F] for q in k},mesh_error={q:spread(f,[x["heat_W_K"][q] for x in F]) for q in k},published_miss=WARM,by_hand=dict(plate_W_K_at_1_l_s=[.45,.60],how="laminar flow through 10 slots 3 mm wide, about 12 deep, 100 long: 0.60 with entry effect and all air through the ribs (analysis/leg2/onelayout.py), 0.50 with the settled Nu 4.44 alone, 0.46 if only 0.6 of the air goes through the ribs; 1.14 would be all air at plate temperature",source_note="Nu 4.44 for a slot 4 to 1 read in a search extract; the page itself was not opened"),knee_motor="counted with no fan air in the sums; the second code's model ends below the motor's top",card_beside={n:o["meshes"][-1]["W_K"] for n,o in out.items()},card_note="for comparison only: in part of its cells the card's air leaves the range between room and wall")
    for o in out.values():
        for a in("plate","ankle_motor","knee_motor"): o["mesh_error"].pop(a)
        for m in o["meshes"]: m.pop("W_K")
    Y={r["cell_mm"]:r for r in (json.load(open(f)) for f in glob.glob(D+"/release_*.json"))}
    if F: out={f"OpenFOAM, {F[0]['dp_Pa'][0]:g} Pa at each fan":dict(meshes=[dict(cell_mm=x["h"],cells=x["cells"],flow_l_s=x["l_s"]["sum"],left_l_s=x["l_s"]["left"],pressure_Pa=x["dp_Pa"][0],closes_to_pct=Y[x["h"]]["off_percent"]) for x in F],mesh_error=dict(flow=spread([x["h"] for x in F],[x["l_s"]["sum"] for x in F]))),**out}
    if not out: sys.exit("REFUSED: no flow at all")
    J=dict(made_from=leg.fingerprint(),commit=rev,programs_of_commit=programs(),case=case,as_drawn=case=="N",what="Cooling air driven by both fans through the leg. Solved, not measured. Nothing here has been built.",check="check.json: published comparisons with their misses",unit="W/K: heat from the surface into the air for each degree between surface and room",flows=dict(source="OpenFOAM where it is named, else a lattice Boltzmann code on a card as a second opinion",curves=out,meshes_left_out=[dict(cell_mm=h_,case=n,off_percent=o_) for h_,n,o_ in bad]),heat=heat,other_code=F,cases={},
        assumed=["no warm air rising by itself: only the fans move the air","room air still, 30 C where degrees are given","standing, knee straight","air at one density","fan as an even push over its disc, no swirl","fan curves straight from the data sheet's two ends; unlucky = 0.7 of it","no dust in the filter"])
    json.dump(J,open(to+"/result.json","w"),indent=1)
    f=to+"/field.json"          # the page's lines of air name the same commit
    if os.path.exists(f): q=json.load(open(f)); q.update(made_from=rev,air_case=case); json.dump(q,open(f,"w"),separators=(",",":"))
    print("heat",json.dumps(heat)[:700])
    for n,o in out.items(): print(n,"|",json.dumps(o["meshes"][-1]),"|",json.dumps({k:v.get("change_by_last_refinement_pct") for k,v in o["mesh_error"].items()}))
if __name__=="__main__": published(sys.argv[2]) if sys.argv[1]=="published" else release(*sys.argv[2:6]) if sys.argv[1]=="release" else result(*sys.argv[2:6])
