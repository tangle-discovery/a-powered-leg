"""What broke in service: every report on external knees, feet and complete legs, and on one bone-anchor fuse, in the FDA's MAUDE base, and every US recall of the same.
python -I events.py CACHE_DIR   (JSON pages from api.fda.gov, 100 a page; product codes ISY ISH ISW KFX, and PJY for the bone anchor). Counts by words, so treat them as +-10 %.
MAUDE is what makers and users chose to report. It has no denominator, so these are not rates, and a report is not proof of cause."""
import json,re,sys,glob,collections as C,os
d=sys.argv[1]; T=lambda x,k="":" ".join(t["text"] for t in x.get("mdr_text",[]) if k in t.get("text_type_code","")).lower().replace("\n"," ")
def load(p):
    D={}
    for f in sorted(glob.glob(os.path.join(d,p))):
        for x in json.load(open(f)).get("results",[]): D[x["mdr_report_key"]]=x
    return list(D.values())
E=load("p_*.json"); B=lambda x:x["device"][0].get("brand_name","").upper(); o={}
NOF=r"(did not fall|no fall|not fall|without fall)"; FELL=lambda t:bool(re.search(r"\b(fell|fall|falls|fallen)\b",re.sub(r"(fell|fallen|falling|falls|fall) (off|out|from the abut)|"+NOF+r"[^.;]*","",t)))
mp=[x for x in E if re.search(r"C-LEG|GENIUM|KENEVO|RHEO|COMPACT|SYMBIONIC|POWER KNEE",B(x))]; inj=[x for x in mp if x["event_type"] in("Injury","Death")]
GW=r"buckl|gave way|give way|giving way|no resistance|lost (all |its )?resistance|loss of (stance )?resistance|collaps|free (mode|swing)|no stance|did not (hold|lock|support)|without resistance|suddenly free|knee was open"
LK=r"lock(ed|s)? up|\bstiff|did not (switch|bend|flex|release)|no stance release|knee locked|freez|blocked"
NO=r"no (relevant )?(error|failure|defect|malfunction|fault)[^.]{0,40}(which may|detect|found|could be|identified)|within specification|no relevant error|could not be (reproduced|replicated)|no defect detectable"
ev=[x for x in inj if re.search(r"evaluation|investigation",T(x,"Manufacturer")) and not re.fullmatch(r"\s*",T(x,"Manufacturer"))]; done=[x for x in inj if re.search(NO,T(x))]
found=[x for x in inj if not re.search(NO,T(x)) and re.search(r"(evaluation|investigation|inspection)[^.]{0,80}(showed|found|revealed|determined|confirmed)|solder|defective|root cause",T(x,"Manufacturer"))]
o["microprocessor_knees"]=dict(reports=len(mp),injury_or_death=len(inj),with_fall=sum(FELL(T(x)) for x in inj),wearer_says_gave_way=sum(bool(re.search(GW,T(x,"Description"))) for x in inj),wearer_says_locked=sum(bool(re.search(LK,T(x,"Description"))) for x in inj),closed_no_relevant_error=len(done),closed_no_error_yet_gave_way=sum(bool(re.search(GW,T(x,"Description"))) for x in done),some_fault_named=len(found),no_finding_published=len(inj)-len(done)-len(found))
eb=[x for x in E if "EBS" in B(x)]; o["one_polycentric_knee"]=dict(reports=len(eb),bolt_axle_or_screw_loose=sum(bool(re.search(r"(bolt|screw|axle|axis)[^.]{0,80}(loose|back|out|missing|gone|diseng)|loose[^.]{0,40}(bolt|screw|axle)",T(x))) for x in eb),fell=sum(FELL(T(x)) for x in eb))
r=C.OrderedDict(); seen=set(); rec=[]
for c in("ISY","ISH","ISW","KFX"):
    for x in json.load(open(f"{d}/rc_{c}.json"))["results"]:
        if x["res_event_number"] in seen or "LeMaitre" in x["recalling_firm"]: continue
        seen.add(x["res_event_number"]); rec.append(x)
# sorted by hand from the printed reason: what gave out
HAND={"joint, bolt, pin, thread, clamp or adapter":"75488 142592 26747 52982 45388 97954 122724 49024 53342 134240 128151 108756 161205 49508 33652 199879 195707".split(),"brake, valve, hydraulics or lock function":"138816 34311 170317 139437 42906".split(),"battery, wiring, software or electronics":"141250 114411 204706 206945 48263 125089".split(),"carbon spring or foot blade":"194111".split(),"alloy, balance unit, assembly records":"51226 84735 134496".split()}
ids={x["cfres_id"] for x in rec}; o["us_recalls"]=dict(total=len(rec),sorted={k:sum(i in ids for i in v) for k,v in HAND.items()},unsorted=[x["cfres_id"] for x in rec if not any(x["cfres_id"] in v for v in HAND.values())])
P=load("opra_*.json"); A=[x for x in P if "axor" in T(x)]; NOT="has in fact not detached"
off=[x for x in A if re.search(r"(fell|fall|falls|fallen|falling|came|come|slipp)\w* (off|loose|apart)|detach|dislodg|disconnect|disengag|unintentional|released (from|in|while|during|twice)|had released|lost suspension|suddenly the axor",T(x)) and NOT not in T(x)]
o["bone_anchor_fuse_Axor_II"]=dict(all_system_reports=len(P),mention_fuse=len(A),fuse_came_off_or_released=len(off),of_those_wearer_fell=sum(FELL(T(x)) for x in off),says_released_in_bending=sum(bool(re.search(r"releas\w*( \w+){0,3} in bending",T(x))) for x in off),femur_fracture_after=[x["report_number"] for x in off if re.search(r"fractur\w* (their|his|her|the) (femur|hip)|femur fracture|hip fracture",T(x))])
json.dump(o,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"events.json"),"w"),indent=1); print(json.dumps(o,indent=1))
if len(sys.argv)>2:
    for x in {"off":off,"done":done,"found":found}[sys.argv[2]][::int(sys.argv[3])]: print("*",x["report_number"],FELL(T(x)),T(x)[:int(sys.argv[4])])
