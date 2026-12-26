"""python analysis/leg2/heel_service.py FOLDER     change of the heel spring on the finished foot, as steps the prover can judge.
On the bench the spring goes in before the foot blade; when it is changed, cowl, block and all the rest are already there. This writes into FOLDER a copy of order/ in which spring, foot blade, heel screw and ball bolts go on last, on the bench 'leg', just before the sole.
Then: CPUS=16 FOLDER/order/farm.sh --main FOLDER/order/main.draft.json --only steps ankle foot      the prover judges every step in both directions, so the way out is judged with it.
Also writes order/service-heel.json: the pack, the steps out and in, when to change (sum of damage after Miner). Drawn and computed, never done on a real foot."""
import sys,os,json,shutil
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D=os.path.abspath(sys.argv[1]); os.makedirs(D,exist_ok=True)
NEW={"foot.040":"foot.062","foot.041":"foot.063","foot.042":"foot.064","foot.043":"foot.065"}
SOLE=["foot.070","foot.071","foot.071a","foot.072","foot.072a","foot.073","foot.073a","foot.073b"]
shutil.copytree(R+"/order",D+"/order",dirs_exist_ok=True,ignore=shutil.ignore_patterns("__pycache__"))
for n in("v2","analysis"):
    if not os.path.lexists(D+"/"+n): os.symlink(R+"/"+n,D+"/"+n)
p=D+"/order/foot.json"; d=json.load(open(p))
for s in d["steps"]:
    if s["id"] in NEW: s.update(id=NEW[s["id"]],bench="leg")
d["steps"].sort(key=lambda s:s["id"]); json.dump(d,open(p,"w"),indent=1)
p=D+"/order/main.draft.json"; m=json.load(open(p)); i=[s.get("do") for s in m["steps"]].index("foot.061"); m["steps"][i+1:i+1]=[dict(do=q) for q in NEW.values()]; json.dump(m,open(p,"w"),indent=1)
# ---------------------------------------------------------------- when to change it
H=json.load(open(R+"/analysis/leg2/heel_fe.json")); g=H["finalists"]["spool"]["shear_strain"]; a,b=g["970"][-1],g["1380"][-1]; UP=1.05          # the strain still grows by about 4 % on the finest mesh: 5 % on top
strain=lambda F:(a*F/970 if F<970 else a+(b-a)*(F-970)/410)*UP; life=lambda F:1e5/strain(F)**5
MIX=((970,.90),(1150,.09),(1380,.01)); SC=5.; YEAR=1.5e6; rows=[]
for kg in(60,80,100):
    k=kg/100; dm=sum(s/life(F*k) for F,s in MIX); n=1/dm; rows.append(dict(wearer_kg=kg,forces_N=[round(F*k) for F,_ in MIX],strides_to_break=round(n,-4),planned_after_strides=round(n/SC,-4),months=int(min(12,12*n/SC/YEAR))))
out=dict(about="Made by analysis/leg2/heel_service.py. Drawn and computed, never done on a real foot.",part="foot/heel_spring with both steel ends and ring",
 look="every 3 months: gap at a steel rim that takes a sheet of paper, cracks, a heel that sinks deeper or squeaks",change="after the months in the table for the wearer's weight, never later than 12; or at once at any of the signs",
 table=rows,sum=dict(rule="Miner: shares of strides divided by the strides each force alone would take, added up",life="strides = 100000 / shear strain^5, a rule for soft natural rubber seen only in a search; used for polyurethane as an assumption",shares_assumed={str(F):s for F,s in MIX},shares_note="970 N is the walker's first estimate for 100 kg at 1.3 m/s; 1150 and 1380 N and all shares are assumed; force taken as proportional to weight",strain_added=UP,divided_for_scatter=SC,scatter_note="rubber parts scatter by several times; 5 is assumed",strides_a_year=YEAR,strides_note="the coordinator's figure; the discs' wear table in order/ankle.json counts 0.73 million a year"),
 material=dict(name="cast polyurethane elastomer, polyether type (PTMEG with MDI or TDI), 80 Shore A",why="polyether bears damp warmth; polyester is taken apart by it and is not allowed here",known_from="general knowledge of the two types; no data sheet opened",open=["stiffness at -10 and 40 C: NOT KNOWN, no sheet opened, so no curve is given. At -10 C the heel may be hard as a stone until it is walked warm","fatigue test in bending or squeezing","creep"]),
 pack=[dict(what="heel spring: spool with both steel ends and ring",count=1),dict(what="flat screw M6 x 12, new",count=1),dict(what="medium thread lock, small tube",count=1),dict(what="hex key 2.5 with ball end",count=1),dict(what="hex key 4",count=1),dict(what="hex key 5",count=1),dict(what="torque key 2 to 15 Nm",count=1),dict(what="paint pen for the new screws",count=1)],
 told_to_the_wearer="printed on the top blade in front of the ankle (foot/label); wear table in order/ankle.json",who="a workshop",time="nobody has done it, so no time is given",
 out=[q for q in SOLE[::-1]]+list(NEW.values())[::-1],**{"in":list(NEW.values())+SOLE},
 steps_are="foot.062 to 065 are foot.040 to 043 done on the finished foot",proof=dict(folder="made new by heel_service.py",result="not judged yet"))
q=R+"/order/service-heel.json"
if os.path.exists(q): out["proof"]=json.load(open(q)).get("proof",out["proof"])
json.dump(out,open(q,"w"),indent=1); [print(r) for r in rows]
