"""python making/recount/1.py [FOLDER]     weight of the leg, recounted
Route: water it would push away. The volume inside each piece's skin of triangles, times a handbook density read from the piece's own recipe ("made" in order/*.json), not from its colour.
Pieces that are bought whole are then weighed from their makers' sheets instead: motors 135 g (TQ ILM50x14), cells 45.8 to 48.5 g (shops' and maker's figures for the P26A), drive boards 14.6 g (moteus n1)."""
import re,sys
from solids import *
# g/cm3: low, mid, high. Handbook figures; the wide ones are mixtures
D=dict(al7=(2.79,2.81,2.83),al6=(2.68,2.70,2.72),ti=(4.41,4.43,4.45),steel=(7.7,7.82,7.87),stainless=(7.7,7.8,8.0),lam=(7.4,7.6,7.7),copper=(8.0,8.9,8.96),coil_wound=(4.5,6.0,7.2),bronze=(8.7,8.8,8.9),brass=(8.4,8.5,8.6),nickel=(8.5,8.8,8.9),
 magnet=(7.4,7.5,7.6),carbon=(1.48,1.55,1.60),rubber=(1.05,1.15,1.35),silicone=(1.05,1.12,1.25),pa=(1.00,1.05,1.14),pagf=(1.25,1.35,1.45),plastic=(1.05,1.25,1.45),pc=(1.19,1.20,1.21),glass=(2.2,2.3,2.5),foam=(.03,.12,.30),eva=(.12,.18,.28),pufoam=(.10,.25,.60),fabric=(.5,.8,1.15),
 epoxyfill=(1.4,1.6,1.9),friction=(1.7,2.0,2.4),pcb=(1.9,2.1,2.5),cable=(2.8,4.2,5.5),kapton=(1.0,1.3,1.45),ptfe=(2.1,2.17,2.2),chip=(1.9,2.3,3.2),ceramic=(4,5,6),solder=(7.4,7.8,8.4),label=(1.1,1.4,1.6),cap=(1.4,1.7,2.0),fanmotor=(3.5,5.,6.5),lace=(1.1,3.,6.))
LOOK=dict(al_titan="al7",al_black="al6",al_milled="al6",al_bead="al6",steel="steel",steel_ground="steel",steel_black="steel",braid_steel="steel",ti="ti",carbon="carbon",carbon_satin="carbon",carbon_edge="carbon",paint_titan="carbon",silicone_dark="silicone",silicone="silicone",rubber="rubber",rubber_orange="rubber",plastic_black="plastic",
 plastic_white="plastic",nylon="pa",foam="foam",fabric="fabric",glass="pc",chip="chip",copper_bar="copper",copper_wire="copper",pcb="pcb",pcb_gold="copper",laminations="lam",bronze="bronze",brass="brass",nickel="nickel",magnet="magnet",cell_wrap="label",kapton="kapton",ptfe="ptfe",solder="solder",ceramic="ceramic",label="label",led="chip",heatshrink="label",braid_nylon="pa",paint_orange="al6",
 cable_black="cable",cable_red="cable",cable_blue="cable",cable_white="cable",cable_orange="cable")
# what the recipe says beats what the colour says; first match counts
SAY=[("7075","al7"),("Ti-6Al|titanium","ti"),(r"polycarbonate","pc"),("borosilicate","glass"),("EVA","eva"),("two-part polyurethane","pufoam"),("glass-filled|glass filled","pagf"),("PA12|nylon powder|polyamide rod","pa"),("epoxy resin with mineral","epoxyfill"),("fibres, resin and filler","friction"),
 ("carbon cloth|carbon fabric|carbon offcut","carbon"),(r"52100|100Cr6|42CrMo4|51CrV4|bearing steel|low carbon steel|steel bar|steel wire|alloy steel|steel plate|17-4PH|steel tube","steel"),("6061|6082|5052|aluminium bar|aluminium tube|aluminium foil etched","al6"),("bronze","bronze"),("silicone","silicone"),("brass","brass")]
MOTOR=re.compile(r"^(lamination|coil|magnet|back_iron|slot_liner|star_ring|stator_ring)$")
def kind(m,q,rec):
    made=" ; ".join(rec.get("made") or []); i=q["id"]
    if m=="kdrive" and i=="brake_coil": return "coil_wound"
    if m=="boards" and i=="cap_can": return "cap"
    if m=="boards" and i=="fan_motor": return "fanmotor"
    if i=="lace": return "lace"
    if q["mat"].startswith("cable") and "plug" not in i: return "cable"
    if q["mat"].startswith("cable"): return "plastic"
    if q["mat"] in("solder","pcb","pcb_gold","ceramic","label","led","foam","kapton","ptfe","chip","magnet","laminations") and "EVA" not in made and "two-part poly" not in made: return LOOK[q["mat"]]
    for w,d in SAY:
        if re.search(w,made): return d
    return LOOK.get(q["mat"],"plastic")
T={}; by={}; unknown=set(); bought={}
for m in modules():
    rec=record(m)
    for q in out(m)["parts"]:
        v,f=mesh(m,q["id"]); n=len(q["T"]); cm3=n*volume(v,f)/1000; d=kind(m,q,rec.get(q["id"],{})); lo,mid,hi=D[d]
        if q["mat"] not in LOOK: unknown.add(q["mat"])
        w=[cm3*x for x in (lo,mid,hi)]; s="skip"
        if m in("kdrive","adrive") and MOTOR.match(q["id"]): bought.setdefault("motor "+m,[0,(130,135,140)]); bought["motor "+m][0]+=w[1]; w=None
        elif m=="battery" and q["id"].startswith("cell_"): bought.setdefault("ten cells",[0,(458,470,485)]); bought["ten cells"][0]+=w[1]; w=None
        elif m=="boards" and q["id"].startswith("n1_"): bought.setdefault("two drive boards",[0,(28,29.2,34)]); bought["two drive boards"][0]+=w[1]; w=None
        if w: a=T.setdefault(m,[0,0,0]); T[m]=[x+y for x,y in zip(a,w)]; b=by.setdefault(d,[0.,0.]); b[0]+=cm3; b[1]+=w[1]
own={"motor kdrive":"kdrive","motor adrive":"adrive","ten cells":"battery","two drive boards":"boards"}
for k,(w,s) in bought.items(): T[own[k]]=[x+y for x,y in zip(T[own[k]],s)]
if unknown: print("materials without a density of their own, taken as plastic:",unknown)
S=lambda ms:[sum(T[m][i] for m in ms) for i in range(3)]
rest=[m for m in T if m!="socket"]; W0,W1=S(rest),S(T)
mid=lambda w:round(w[1]*1.01/1000,2)        # 1 %: grease, glue, thread lock, paint, solder that nobody draws; assumed
half=lambda w:round(max(w[2]-w[1],w[1]-w[0])/1000*.6+.01*w[1]/1000,2)      # the densities do not all miss to the same side: .6 of the sum, my judgement
save(1,dict(name="Weight of the leg",unit="kg",without_socket=dict(theirs=mid(W0),spread=half(W0)),with_socket=dict(theirs=mid(W1),spread=half(W1)),
 sections_g={m:[round(x) for x in T[m]] for m in sorted(T)},bought_whole={k:dict(drawn_solids_would_weigh_g=round(w),sheet_g=s[1]) for k,(w,s) in bought.items()},
 kinds_of_stuff_g={k:[round(a,1),round(b)] for k,(a,b) in sorted(by.items(),key=lambda t:-t[1][1])},would_worry_me_percent=5))
