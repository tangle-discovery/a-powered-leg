"""python order/tests/test_prove.py      [-j 3] [-t 120] [case ..]   plants one fault at a time in a small sound assembly and runs the whole program on it, as an owner would. The sound one must pass, every planted fault must be refused, for the right reason
The assembly: a housing with a stepped bore open at the top; in it a bearing (rings, 9 balls as one bought piece each), a circlip in its groove, a shaft with a shoulder, a cover with four M3 screws; beside it an arm on a pivot, carried by a cradle, that swings."""
import sys,os,json,tempfile,subprocess,shutil,copy,numpy as np, manifold3d as m3
from math import *
H=os.path.dirname(os.path.abspath(__file__)); PROVE=os.path.join(os.path.dirname(H),"prove.py"); os.environ["SLOT_HELD"]="1"; I=[1,0,0,0,0,1,0,0,0,0,1,0]
# SLOT_HELD: the drawing scripts inside a case wait for nobody. Without it they waited, on a full farm, for the whole machine to hold under 11 GB, up to 30 minutes, and four cases ran out of time for no reason of their own
at=lambda x,y,z:[1,0,0,x,0,1,0,y,0,0,1,z]
def cyl(r,h,z=0,x=0,y=0,n=96): return m3.Manifold.cylinder(h,r,r,n).translate([x,y,z])
def tube(ro,ri,h,z=0): return cyl(ro,h,z)-cyl(ri,h+2,z-1,n=88)
def box(a,b): return m3.Manifold.cube([q-p for p,q in zip(a,b)]).translate(list(a))
ROWS=("sound seal row","seal figures do not add up","seal percent is wrong","seal misses one face","seal row without a source")
SEAL=(*ROWS,"rubber without a row","sound squeezed pad","squeeze nobody declared","pad drawn too deep","pad not squeezed at all")
COIL={"sound spring pressed":(1.2,1.),"spring pressed beyond its row":(.5,1.),"spring shorter than solid":(1.2,2.),"spring without a row":None,"thin arm through the spring":(.5,1.),"sound spring pressed at a slant":(1.2,1.)}
HOOK={**{q:1.5 for q in COIL},"sound hook":1.5,"hook stands 0.2 deep":.2,"hook misses":-.3,"spring pushes the hook away":1.5,"nobody says how the spring pushes":1.5}; RING={"sound circlip in its groove":13.7,"circlip out of its groove":12.95,"circlip hardly in its groove":13.2,"nobody says what holds the circlip":13.7}
IRON=("sound joint, iron reaches it","iron shut out","joint names no tool"); CHIP=("sound soldered chip","chip beside its pad","way found","chip under a cap"); STRAP=("stiff link has a way","stiff link shut in")
CUFF=("sound cuff stays","cuff turned along","arm strikes the cuff that stays","cuff stays for no reason","sound soft cuff stays, tied back","soft cuff stays, not tied back")
def solids(f):
    """id: (material, solid, places). f: the planted fault"""
    P={}; holes=[(17*cos(a),17*sin(a)) for a in(pi/4,3*pi/4,5*pi/4,7*pi/4)]
    h=box((-22,-22,0),(22,22,40))-cyl(13,60,10)-cyl(8,60,-5)-(cyl(13.8,1.2,22))
    for x,y in holes: h-=cyl(1.2 if f!="no hole" else .3,12,30,x,y,24)      # tapped: core 2.4 under a 3.0 screw
    P["housing"]=("al",h,[I])
    P["bearing_outer"]=("steel",tube(13,10.9,8,10)-ring_groove(),[I]); P["bearing_inner"]=("steel",tube(9.1,6,8,10)-ring_groove(),[I])
    P["bearing_ball"]=("steel" if f!="nylon ball called bent" else "nylon",m3.Manifold.sphere(1.5,28),[at(10*cos(2*pi*k/9),10*sin(2*pi*k/9),14) for k in range(9)])
    P["circlip"]=("steel",tube(13.7,11.6,1,22.1)-box((8,-3,20),(15,3,25)),[I])
    s=cyl(6,50,2)+(cyl(8,2,18) if f!="shoulder below" else cyl(8,2,8.02)); P["shaft"]=("steel",s,[I])
    if f=="shoulder below": P["housing"]=("al",h-cyl(9,60,5),[I]) 
    c=box((-22,-22,40),(22,22,44))-cyl(6.3,20,30)
    for x,y in holes: c-=cyl(1.6,20,35,x,y,24)
    P["cover"]=("al",c,[I]); P["screw_m3"]=("steel_black",cyl(1.5,12,-8,n=24)+cyl(2.75,3,4,n=24),[at(x,y,40) for x,y in holes])
    if f=="no key room": x,y=holes[0]; P["shelf"]=("al",box((6,6,58),(22,22,60))+box((22,8,0),(24,22,60))-cyl(3.2,20,50,x,y),[I])      # the screw passes, a driver 8 thick does not
    if f=="key cannot turn": x,y=holes[0]; P["shelf"]=("al",(cyl(6,66,44)-cyl(4,80,40)).translate([x,y,0]),[I])
    if f=="two in one place": P["bearing_ball"][2][3]=P["bearing_ball"][2][2]
    P["arm"]=("al",(box((60,-4.8,10),(68,4.8,70))-cyl(2,20,0).rotate([90,0,0]).translate([64,10,20])),[I]); P["stand"]=("al",(box((50,5,0),(78,9,30))+box((50,-9,0),(78,-5,30))+box((50,-9,-4),(78,9,0))-cyl(2,40,0).rotate([90,0,0]).translate([64,20,20])),[I]); P["pivot"]=("steel",cyl(2,22,0).rotate([90,0,0]).translate([64,11,20]),[I])      # comes out at both sides
    P["base"]=("al",box((-22,-22,-8),(78,22,-4))+box((-22,-22,-4),(22,22,0))-cyl(9,10,-5),[I])
    P["post"]=("al",box((80,-4,-4),(84,4,60))+box((78,-4,-8),(84,4,-4)),[I])
    if f=="swing strikes": P["stand"]=("al",P["stand"][1]+box((50,-9,30),(55,9,66)),[I])
    # a lug with a screw that comes out below its thread and a pressed pin: the faults that lie just at the limits
    b={"ledge bites 0.12 d":.36,"ledge bites 0.1 d":.30}.get(f,-.1); u=box((28,-20,-4),(44,-8,16))+box((42,-20,16),(44,-8,24))+box((36+2.75-b,-20,22),(44,-8,24))
    u-=cyl(1.2,30,{"hole 1 mm too shallow":5}.get(f,-5),36,-14,24) if f!="thin thread" else cyl(1.55,30,-5,36,-14,24)-(cyl(3,.25,10,36,-14)-cyl(1.2,9,8,36,-14,24))
    if f=="thin wall under the thread": u+=cyl(2,.2,5,36,-14)
    u-=cyl(.4,40,0).rotate([90,0,0]).translate([36,10,3.8])
    if f=="wire under the screw": P["wire"]=("cable_red",cyl(.25,14,0,n=24).rotate([90,0,0]).translate([36,-7,4.05]),[I])
    u-=cyl(1.35 if f=="pin hole 0.3 too small" else 1.5,20,10,31,-14,40); P["lug"]=("al",u,[I]); P["lug_screw"]=("steel_black",cyl(1.5,12,4,36,-14,24)+cyl(2.75,3,16,36,-14,96),[I]); P["lug_pin"]=("steel",cyl(1.5,10,10,31,-14,48),[I])
    # a spindle with a true round thread, lead 4, and a nut with the same thread inside
    P["spindle"]=("steel",helix(5,1.0,4,24).translate([-30,0,0])+cyl(8,8,-8,-30,0),[I]); P["nut"]=("steel",(cyl(7,8,14)-helix(5,1.0,4,60,.12).translate([0,0,-12])).translate([-30,0,0]),[I])
    # a captive screw: goes in 8 mm proud and is turned home later
    P["cap_lug"]=("al",box((28,8,-4),(44,20,16))-cyl(1.2,30,3,36,14,24),[I]); P["cap_screw"]=("steel_black",cyl(1.5,12,4,36,14,24)+cyl(2.75,3,16,36,14,96),[I])
    if f=="neighbour in the stroke": P["strip"]=("al",box((38,12,16.5),(50,16,18)),[I])
    if f=="piece onto a proud screw": P["strip"]=("al",box((38,12,25),(50,16,26)),[I])
    if f=="key has no room at the end": P["strip"]=("al",cyl(6,60,16,36,14)-cyl(4,80,10,36,14),[I])
    if f=="key has no room half way out": P["strip"]=("al",cyl(25,17,77,36,14)-cyl(4,80,50,36,14),[I])      # a plate above the key: at home its arm turns just under it
    if f=="no two fingers at a deep screw": P["strip"]=("al",cyl(25,3,77,36,14)-cyl(7.6,20,70,36,14),[I])      # a thin plate above the key, its hole wide enough for one fingertip but not for two beside the head
    if f in HOOK: P["post"]=("al",P["post"][1]+box((83,-4,50),(88,4,54)),[I]); P["latch"]=("al",box((88-HOOK[f],-4,44),(93,4,49.95)) if f!="thin arm through the spring" else box((86.5,-4,48),(93,4,49.95))+box((92.6,-4,44),(93,4,48.1)),[I])      # a latch that stands under the post's nose
    if f in COIL: P["coil"]=("steel",box((93.1,-2,45),(95.5,2,49)),[I])      # stands outside the latch, 2.4 long; the latch is pinched 1 mm
    if f in RING: P["circlip"]=("steel",tube(RING[f],11.6,1,22.1)-box((8,-3,20),(15,3,25)),[I])
    if f in CHIP: P["land"]=("pcb_gold",box((80.5,-2,60),(83.5,1,60.1)),[I]); P["chip"]=("chip",box((80.5,-2,60.1),(83.5,1,61)) if f!="chip beside its pad" else box((80.5,1.1,60.02),(83.5,3.9,61)),[I])
    if f=="chip under a cap": P["cap"]=("al",box((79,-3.9,60),(85,3.9,64))-box((79.8,-2.9,59),(84.2,1.9,62)),[I])
    if f in IRON: P["land"]=("pcb_gold",box((80.5,-2,60),(83.5,1,60.1)),[I]); P["joint"]=("solder",box((81.5,-1,60.1),(82.5,0,60.5)),[I]); P["chip"]=("chip",box((82.6,-1.5,60.1),(83.5,.5,62)),[I])
    if f=="iron shut out": P["cap"]=("al",box((79,-3.9,60),(85,3.9,66))-box((79.8,-2.9,59),(84.2,1.9,64)),[I])
    if f in CUFF: P["cuff"]=("rubber" if "soft cuff" in f else "al",box((68,-4,60),(84,4,62))+(box((58,4.9,60),(70,8,62))+box((68,3,60),(70,8,62))+box((57,-4,60),(59.5,8,62)) if f=="arm strikes the cuff that stays" or "soft cuff" in f else box((70,-4,60),(71,4,62))),[I]); P["roof"]=("al",box((84,-4,50),(87,4,66))+box((76,-4,62.5),(87,4,66)),[I])
    if f in STRAP: x=.9 if f!="stiff link shut in" else -.2; P["strap_a"]=("rubber",box((79,-3.9,60),(81,3.9,60.9)),[I]); P["link"]=("steel",box((81,-1,60),(83,1,60.9)),[I]); P["cap"]=("al",box((79,-3.9,61+x),(85,3.9,64))+box((83.2,-3.9,60),(85,3.9,62)) if f!="stiff link shut in" else box((81,-3.9,61),(85,3.9,64))+box((83.1,-3.9,60),(85,3.9,61))+box((81,-3.9,60),(83.1,-1.1,61))+box((81,1.1,60),(83.1,3.9,61)),[I])
    if f in SEAL: up={"pad drawn too deep":.9,"pad not squeezed at all":0.,"rubber without a row":0.,**{q:0. for q in ROWS}}.get(f,.3); P["pad"]=("rubber",box((79,-5,60-up),(85,5,70)),[I])      # a rubber pad pressed on the post
    if f in ROWS: P["lid"]=("al",box((79,-5,70 if f!="seal misses one face" else 70.2),(85,5,73)),[I])
    if f=="floating ball": P["bearing_ball"][2][8]=at(0,60,80)
    if f=="thin wall far away": P["housing"]=("al",P["housing"][1]+box((0,0,80),(3,.6,80.2))+box((0,0,0),(.1,.1,.1)),[I])
    return P
def helix(r,a,lead,h,grow=0.):
    """a bar whose round cross-section stands a mm beside the axis and turns once in lead mm: the simplest true thread"""
    return m3.Manifold.extrude(m3.CrossSection.circle(r+grow,32).translate([a,0]),h,int(h/lead*24),360*h/lead)
def ring_groove():
    t=m3.CrossSection.circle(1.56,28).translate([10,0]).revolve(64); return t.translate([0,0,14])
def step(i,bench,add,along,**k): return dict(dict(id=i,bench=bench,add=add,along=along,way="straight",hand="fingers from above",why="test",source="a workshop could"),**k)
def fill(f):
    """a ball bearing filled as it is really done: the inner ring goes to one side, each ball drops into the crescent, moves out into the groove and slides round; then the ring is centred and the balls are spread"""
    A=dict(pivot=[0,0,0],axis=[0,0,1]); mv=lambda i,m,**k:dict(id=i,bench="bearing",move=m,why="filling",**k); ball=lambda m:f"t/bearing_ball[{m%9}]"; packed=lambda m:17.4*m-40*m
    if f in("ball called bent","nylon ball called bent"): return [step("b2","bearing",["t/bearing_ball"],[0,0,-1],way="bent",because="snapped in")]
    if f=="ring excused as a ball": return [step("b2","bearing",["t/bearing_ball"],[0,0,-1],way="laid",because="closed track",track="fed through a tube")]
    S=[mv("b1c","t/bearing_inner",by=[-1.75 if f!="ring not moved far enough" else -1.,0,0])]
    for m in(4,-4,3,-3,2,-2,1,-1,0):
        S.append(step(f"b2.{m}","bearing",[ball(m)],[0,0,-1],turned=dict(A,deg=-40*m),offset=[-.65,0,0],held={"until":f"b2.{m}o","by":"tweezers"}))
        if m==0 and f=="ring hits a ball": S.append(mv("b2c","t/bearing_inner",by=[1.75,0,0]))
        S.append(mv(f"b2.{m}o",ball(m),by=[.65,0,0]))
        if m: S.append(mv(f"b2.{m}r",ball(m),deg=17.4*m,**A))
    if f!="ring hits a ball": S.append(mv("b2c","t/bearing_inner",by=[1.75,0,0]))
    o=(4,-4,3,-3,2,-2,1,-1); S.append(mv("b2s",[ball(m) for m in o],deg=[-packed(m) for m in o],**A))
    if f=="ring left beside its place": S=[q for q in S if q["id"]!="b2c"]
    return S
def record(f):
    d=[0,0,-1]; key={"name":"hex key 2.5","d":3,"l":56,"at":"head"}
    S=[step("b1","bearing",["t/bearing_outer"],d),step("b1b","bearing",["t/bearing_inner"],d,held={"until":"b1c","by":"the other hand"}),*fill(f),
       step("m1","leg",["t/base"],None),step("m2","leg",["t/housing"],d),step("m3","leg",["bench:bearing"],d),step("m4","leg",["t/circlip"],d,way="bent",because="squeezed with pliers, springs into its groove"),step("m5","leg",["t/shaft"],d),
       step("m6","leg",["t/cover"],d),step("m7","leg",["t/screw_m3"],d,way="turns",tool=key),step("m8","leg",["t/stand"],d),step("m9","leg",["t/post"],[-1,0,0])]
    S[0]["along"]=None
    S+=[step("a1","arm",["t/arm"],None),step("m10","leg",["bench:arm"],d),step("m11","leg",["t/pivot"],[0,-1,0]),step("m12","leg",["tool:cradle"],[0,-1,0]),
        dict(id="m13",bench="leg",move="bench:arm",pivot=[64,0,20],axis=[0,1,0],deg=-8.5,why="test"),dict(id="m14",bench="leg",move="bench:arm",pivot=[64,0,20],axis=[0,1,0],deg=8.5,why="test"),dict(id="m15",bench="leg",remove="tool:cradle",along=[0,1,0],why="test")]
    S+=[step("m20","leg",["t/lug"],d),step("m21","leg",["t/lug_pin"],d),step("m22","leg",["t/lug_screw"],d,way="turns",tool=key)]
    w=dict(pivot=[-30,0,0],axis=[0,0,1],lead={"nut turned the wrong way":-4,"nut with a wrong lead":3.5}.get(f,4)); side=2 if f=="turned home sideways" else 0
    S+=[step("n1","leg",["t/spindle"],d),step("n2","leg",["t/nut"],d,turned=dict(w,deg=1080),held={"until":"n3","by":"fingers"}),dict(id="n3",bench="leg",move="t/nut",why="screwed on",deg=-1080,**w)]
    S+=[step("c1","leg",["t/cap_lug"],d),step("c2","leg",["t/cap_screw"],d,way="turns",tool=key,offset=[-side,0,8]),dict(id="c3",bench="leg",move="t/cap_screw",by=[side,0,-8],way="turns",tool=key,why="turned home on the leg")]
    if f in("neighbour in the stroke","piece onto a proud screw"): S.insert(-1,step("c2b","leg",["t/strip"],[-1,0,0]))
    if f=="key has no room at the end": S.insert(-1,step("c2b","leg",["t/strip"],d))
    if f in("key has no room half way out","no two fingers at a deep screw"): S.pop(); S[-1].pop("offset"); S.insert(-1,step("c2b","leg",["t/strip"],d))
    if f in("sound captive","captive screw never home","captive screw held for nothing"):      # put in proud on a bench of its own, brought to the leg like that, turned home there
        x=S.pop(); S[-2]["bench"]=S[-1]["bench"]="cap"; S[-1]["held"]={"until":"c3" if f!="captive screw held for nothing" else "c2a","by":"tape"}; S.append(step("c2a","leg",["bench:cap"],d))
        if f!="captive screw never home": S.append(x)
    if f in("sound held through a swing","hold ends too early"):                # the nut waits in a hand while the arm swings
        x=next(n for n,q in enumerate(S) if q["id"]=="m13"); N=[q for q in S if q["id"] in("n1","n2")]; S=[q for q in S if q not in N]; S[x:x]=N
        if f=="hold ends too early": N[1]["held"]["until"]="m13"
    if f=="nut pushed straight": S=[q for q in S if q["id"]!="n3"]; [(q.pop("turned"),q.pop("held")) for q in S if q["id"]=="n2"]
    if f=="chip under a cap": S.append(step("s0","leg",["t/cap"],d))
    if f in CHIP: S+=[step("s1","leg",["t/land"],d,way="laid",because="printed"),step("s2","leg",["t/chip"],None,way="soldered",because="reflow")]
    if f=="iron shut out": S.append(step("s0","leg",["t/cap"],d))
    if f in IRON: S+=[step("s1","leg",["t/land"],d,way="laid",because="printed"),step("s2","leg",["t/chip"],d,way="soldered",because="set down"),step("s3","leg",["t/joint"],None,way="soldered",because="wire solder",hand="iron")]; f!="joint names no tool" and S[-1].update(tool=dict(name="iron",d=6,l=60,tip=dict(d=1,l=10),at="part"))
    if f in CUFF:
        n=next(n for n,q in enumerate(S) if q["id"]=="m10"); S.insert(n,step("a2","arm",["t/cuff"],d)); n=next(n for n,q in enumerate(S) if q["id"]=="m12"); S.insert(n,step("m11b","leg",["t/roof"],[-1,0,0]))
        for q in S:
            if q["id"] in("m13","m14") and f!="cuff turned along": q["stays"]=dict(pieces=["t/cuff"],because="it lies on the post" if f!="cuff stays for no reason" else "")
            if q["id"] in("m13","m14") and f=="sound soft cuff stays, tied back": q["tails"]=dict(pieces=["t/cuff"],because="it folds")
    if f in STRAP: S+=[step("s0","leg",["t/cap"],d),step("s1","strap",["t/strap_a"],None),step("s2","strap",["t/link"],None,way="laid",because="moulded on"),step("s3","leg",["bench:strap"],None,way="bent",because="rubber")]; S[-2].update(along=[0,-1,0],way="straight")
    if f in HOOK: S.append(step("h1","leg",["t/latch"],[0,1,0]))
    if f in COIL: S+=[step("h2","leg",["t/coil"],[0,1,0])]+[dict(id=q,bench="leg",move="t/latch",by=[v,1.9*v if f=="sound spring pressed at a slant" else 0,0],why="pinched",tails=dict(pieces=["t/coil"],because="pressed together")) for q,v in(("h3",1),("h4",-1))]
    if f in SEAL: S.append(step("p1","leg",["t/pad"],d))
    if f in ROWS: S.append(step("p2","leg",["t/lid"],d))
    if f=="wire under the screw": S.insert(next(n for n,q in enumerate(S) if q["id"]=="m22"),step("m21b","leg",["t/wire"],[0,1,0]))
    at_=lambda i:next(n for n,s in enumerate(S) if s["id"]==i)
    if f=="circlip before bearing": a=S.pop(at_("m4")); S.insert(at_("m3"),a)
    if f in("no key room","key cannot turn"): S.insert(at_("m6")+1,step("m5b","leg",["t/shelf"],d))
    if f=="no key room": S[at_("m7")]["tool"]={"name":"torque driver 2.5","d":8,"l":56,"at":"head"}
    if f=="nothing holds it": S[at_("b1b")].pop("held")
    if f=="piece forgotten": S[at_("m7")]["add"]=["t/screw_m3[0:3]"]
    if f=="piece twice": S[at_("m8")]["add"].append("t/screw_m3[0]")
    if f=="cover before shaft": a=S.pop(at_("m6")); S.insert(at_("m5"),a)
    if f=="reason missing": S[at_("m4")]["because"]=""
    if f=="cradle left inside": S.pop(at_("m15"))
    if f=="swing not undone": S.pop(at_("m14"))
    if f=="thread pushed straight": S[at_("m7")]["way"]="straight"
    if f=="hard thing tied back": S[at_("m6")]["tails"]={"pieces":["t/cover"],"because":"x"}
    if f=="bench never used": S.pop(at_("m10"))
    F=[dict(a="t/screw_m3",b="t/housing",kind="thread",max_mm3=25,why="M3 in a tapped hole, core 2.4"),dict(a="t/shaft",b="t/bearing_inner",kind="press",max_mm3=8,why="same size, meshes cross"),dict(a="t/housing",b="t/bearing_outer",kind="press",max_mm3=8,why="same size, meshes cross"),dict(a="t/housing",b="t/shaft",kind="soft",max_mm3=.6,why="x")][:3]+[dict(a="t/pivot",b=b,kind="press",max_mm3=2,why="same size") for b in("t/stand","t/arm")]+[dict(a="t/lug_screw",b="t/lug",kind="thread",max_mm3=40,why="M3"),*([dict(a="t/cap_screw",b="t/cap_lug",kind="thread",max_mm3=40,why="M3")] if f!="no declared partner" else []),dict(a="t/lug_pin",b="t/lug",kind="press",max_mm3=40,why="pressed")]
    if f in SEAL and f not in ROWS and f!="rubber without a row": F.append(dict(a="t/pad",b="t/post",kind="soft",max_mm3=60,why="pressed on",**({"squeeze":{"mm":.3,"by":"the maker"}} if f!="squeeze nobody declared" else {})))
    if f in COIL: F.append(dict(a="t/coil",b="t/latch",kind="press",max_mm3=20,why="pressed together while the latch is pinched"))
    if f=="no hole": F[0]["max_mm3"]=80
    if f=="fit too small": F[0]["max_mm3"]=5
    if f=="fit not declared": F.pop(0)
    return S,F
HEEL={"stiff nylon strikes":"nylon","rubber not on the soft list":"rubber","soft without a reason":"rubber","soft of another material":"rubber","sound listed soft":"rubber"}      # the heel block strikes the shin; only where it is declared soft is that not judged
STOPS=("sound stops","stop strikes too early","stop is never met","stop with too wide a window","stop the bend goes past","stop nobody declared","slide meets its stop too early","slide never meets its stop","turned latch never meets its stop","stop names no piece","stop of the wrong joint","second piece never meets its stop")
BENDS=(*STOPS,"sound bend","bent knee strikes","bent ankle strikes",*HEEL,"declared slide too short","declared slide runs ahead","declared slide not named","closed discs bite","bent strap bites","bent strap has no shape","strikes only with both bent","strikes between two degrees","thin wire through a thin pin","leaf strikes after it starts","nobody takes the leaf along","the taker does not touch")
ROUND=("flats only","true bite of 0.3 mm3","small bite, drawing changed since","small bite, script does not run")
SCRIPT="""import layout as L; L.MODULES=(*L.MODULES,"t")
from kit import *
K=Kit("t"); at=on_axis((0,0,500),(0,1,0)); nib=lambda r0,r1,a:Rot(0,0,a)*Pos((r0+r1)/2,0,0)*Box(r1-r0,1.5,2)
pin=Cylinder(10,2)+nib(9,11,0); sleeve=Cylinder(16,2)-Cylinder(HOLE,3)-(Cylinder(11.5,GROOVE)-Cylinder(9.5,3))+nib(STOP,12,60)+(Cylinder(14,8)-Cylinder(HOLE,9)).moved(Location((0,0,6.5)))
K.add("pin","pin","steel",pin+Pos(0,0,6.5)*Cylinder(10,8)+Pos(0,0,2)*Cylinder(9,3),at=[at],group="shank"); K.add("sleeve","sleeve","al_milled",sleeve+Pos(0,0,1.5)*(Cylinder(16,2)-Cylinder(12.5,3)),at=[at],group="thigh"); K.done()
"""
def round_pair(f,d):
    """a pin and a sleeve that turns round it with the knee, 0.01 mm of play, drawn by a script with the leg's own tool box. Their flats bite one another; a nib and a stop miss by 0.1 mm, or bite 0.1 x 1.5 x 2 mm. In the changed drawing a skin 0.0005 mm thick lies over the stop, so that its corners alone do not show that it was shortened"""
    v=os.path.join(os.path.dirname(os.path.dirname(H)),"v2"); w=d+"/scripts"; os.makedirs(w+"/out"); os.makedirs(d+"/home"); [shutil.copy(f"{v}/{q}.py",w) for q in("kit","layout","slot")]
    write=lambda stop:open(w+"/t.py","w").write(SCRIPT.replace("HOLE","10.01").replace("STOP",str(stop)).replace("GROOVE","1.999" if "changed" in f else "3")); write(11.1 if f=="flats only" else 10.9)
    subprocess.run([sys.executable,w+"/t.py"],cwd=w,env=dict(os.environ,HOME=d+"/home",V2_OUT=d+"/mesh"),check=True,capture_output=True,timeout=LIMIT); shutil.copy(w+"/out/t.json",d+"/out/t.json")
    if f=="small bite, drawing changed since": write(11.05)
    if f=="small bite, script does not run": open(w+"/t.py","a").write("raise SystemExit(1)\n"); open(w+"/t.py","r+").write("import nothing_of_that_name\n")
    return ["--finer","--scripts",w]
def bending(f):
    """a drive housing that swings back and forward on the knee drive's trunnion inside a frame ring, as at ring_mid; a heel block that turns with the foot under the shin. Clear in the neutral pose, all of them"""
    back=-46 if f=="bent knee strikes" else -56; low=70 if f in("bent ankle strikes",*HEEL) else 88
    def was(m,at,deg): a=radians(-deg); c,q=cos(a),sin(a); return m.translate([-at[0],0,-at[1]]).transform([[c,0,-q,at[0]],[0,1,0,0],[q,0,c,at[1]]])      # where it stands at 0 so that it is here when the joint about at has turned by deg
    K_,A_=(0,500),(0,92); cube=box((-303,80,247),(-297,86,253)); far=30 if f!="strikes only with both bent" else 0; hair=box((397,80,91.5),(403,86,92.5)); leaf=box((55,80,495),(65,86,505))
    more={"thigh_peg":("al",was(cube,K_,100).translate([0,far,0]),[I],"thigh"),"foot_peg":("al",was(cube,A_,15),[I],"foot"),"foot_hair":("al",was(hair,A_,7.5),[I],"foot"),"shin_hair":("al",hair.translate([0,0 if f=="strikes between two degrees" else 30,0]),[I],"shank"),
        "taker":("al",was(box((55,80,489),(65,86,494.9 if f!="the taker does not touch" else 494)),K_,30),[I],"thigh"),"leaf":("al",leaf,[I],"shank"),"leaf_stop":("al",was(leaf,K_,-40 if f=="leaf strikes after it starts" else -115),[I],"shank")}                 # the leaf waits until 30 degrees: 40 degrees on it stands at knee 70; 115 degrees on it would stand at 145, which no knee reaches
    if f in STOPS:                                                       # a block 300 mm from the ankle's axis, 6 mm high, meets its like on the shin 1.15 degrees before the two would be one: at 18.85 if that is at 20. A plate 0.3 mm from its brake, a latch 40 mm long whose end stands 0.3 mm, 0.43 degrees, from its post
        deg={"stop strikes too early":19,"stop is never met":21.5}.get(f,20); lug_=box((-303,120,247),(-297,126,253)); side=lug_.translate([0,20,0])
        more.update(shin_stop=("steel",lug_+side,[I],"shank"),foot_stop=("steel",was(lug_,A_,deg),[I],"foot"),foot_stop_2=("steel",was(side,A_,deg if f!="second piece never meets its stop" else 22),[I],"foot"),
            plate=("steel",box((200,0,300),(202,20,320)),[I],"shank"),brake=("steel",box((202+{"slide meets its stop too early":.1,"slide never meets its stop":.6}.get(f,.3),0,300),(206,20,320)),[I],"shank"),
            latch=("steel",box((200,40,300),(240,46,304)),[I],"shank"),post=("steel",box((236,40,304+(.3 if f!="turned latch never meets its stop" else .8)),(240,46,310)),[I],"shank"))
    if f=="thin wire through a thin pin": more.update(wire_end=("steel",was(box((-300.1,80,247),(-299.9,83,253)),A_,10),[I],"foot"),pin_end=("steel",box((-303,81.2,249.7),(-297,81.8,250.3)),[I],"shank"))
    return {**more,"drive":("al",box((-38,-8,320),(-24,8,420)),[I],"kbody"),"ring":("al",box((back-4,-20,400),(back,20,410))+box((-6,-20,400),(-2,20,410)),[I],"shank"),"heel":(HEEL.get(f,"al"),box((-60,-10,30),(-40,10,60)),[I],"foot"),"shin":("al",box((-60,-10,low),(-40,10,120)),[I],"shank"),
        "plunger":("steel",box((60,-5,92.2),(70,5,100)),[I],"shank"),"disc":("steel",box((60,-5,101),(70,5,103)),[I,[1,0,0,0,0,1,0,0,0,0,1,39]],"shank"),"toe":("al",box((60,-5,82),(70,5,92)),[I],"foot"),"strap":("copper_bar",box((-41,-3,50),(-39,3,95)),[I],"foot")}      # the toe pushes a plunger up as the foot rises
def run(f):
    d=tempfile.mkdtemp(prefix="prove-")
    try: return go(f,d)
    except subprocess.TimeoutExpired: return None
    finally: shutil.rmtree(d,ignore_errors=True)
SCREW=("sound ball screw","two nuts need opposite turns")
def ball_screw(f,d):
    """the ankle drive's screw as a true round thread, lead 4, and nuts on it that slide with the drive's rod. In the other case half the screw has the opposite thread: each nut is clear by itself, but no one way of turning clears both"""
    import importlib.util; sp=importlib.util.spec_from_file_location("lay",os.path.join(os.path.dirname(os.path.dirname(H)),"v2","layout.py")); Y=importlib.util.module_from_spec(sp); sp.loader.exec_module(Y); (x,z),(dx,dz)=Y.A_TRUN,Y.A_DIR
    on=lambda m:m.transform([[dz,0,dx,x],[0,1,0,0],[-dx,0,dz,z]]); bar=lambda h,g,l:m3.Manifold.extrude(m3.CrossSection.circle(5+g,24).translate([1,0]),l,int(l*3),h*360*l/4)
    one=lambda h,z0:(bar(h,0,48).translate([0,0,z0]),(cyl(8,6,z0+20)-bar(h,.4,48).translate([0,0,z0]))); a,na=one(1,4); b,nb=one(-1 if f!="sound ball screw" else 1,52); P={"screw":(a+b,"abody"),"nut":(na,"arod"),"nut_2":(nb,"arod")}; A={}; parts=[]
    for i,(m,g) in P.items(): q=on(m).to_mesh(); A[i+":v"]=np.asarray(q.vert_properties)[:,:3].astype("f4"); A[i+":f"]=np.asarray(q.tri_verts).astype("i4"); parts.append(dict(id=i,name=i,mat="steel",group=g,T=[I],vol_mm3=round(m.volume(),2)))
    np.savez(d+"/mesh/adrive.npz",**A); json.dump(dict(module="adrive",parts=parts),open(d+"/out/adrive.json","w")); return []
def go(f,d):
    if f in(*ROUND,*SCREW):
        for q in("out","mesh","order"): os.makedirs(f"{d}/{q}")
        x=round_pair(f,d) if f in ROUND else ball_screw(f,d); return subprocess.run([sys.executable,PROVE,"--moving",*x,"-v","-j","1","--out",d+"/out","--mesh",d+"/mesh","--order",d+"/order","--cache",d+"/cache"],capture_output=True,text=True,timeout=LIMIT)
    P=solids(f) if f not in BENDS else {}; S,F=record(f); A={}; parts=[]; G={}
    if f in BENDS: P={k:v[:3] for k,v in bending(f).items() if k!='disc' or f not in STOPS}; G={k:v[3] for k,v in bending(f).items()}
    for i,(mat,m,T) in P.items():
        q=m.to_mesh(); A[i+":v"]=np.asarray(q.vert_properties)[:,:3].astype("f4"); A[i+":f"]=np.asarray(q.tri_verts).astype("i4")
        if f=="open mesh" and i=="shaft": A[i+":f"]=A[i+":f"][5:]
        parts.append(dict(id=i,name=i,mat=mat,group=G.get(i,"shank"),T=T,vol_mm3=round(m.volume(),2)))
    soft={"t":{"rubber":["pad"] if f in SEAL else ["heel"] if f in HEEL and f not in("stiff nylon strikes","rubber not on the soft list") else ["strap_a"] if f in STRAP else ["cuff"] if "soft cuff" in f else [],"cable":["wire"] if "wire" in P else []}}; why={"rubber":dict(why="" if f=="soft without a reason" else "it is made to be squeezed",squeezed=True,materials=["rubber" if f!="soft of another material" else "foam"]),"cable":dict(why="it bends",materials=["cable_red"])}
    if f=="stale list": parts[0]["vol_mm3"]*=1.5
    for q in("out","mesh","order"): os.makedirs(f"{d}/{q}")
    np.savez(d+"/mesh/t.npz",**A); json.dump(dict(module="t",parts=parts),open(d+"/out/t.json","w")); json.dump(dict(reasons=why,soft=soft),open(d+"/order/soft.json","w")); kinds={i:dict(does="x",without="x",made=["bar","turned","gauged"],size={"from":"assumed"},mass_g=None) for i in P}
    f in BENDS or kinds["circlip"].update(flex={"mm":.8 if f!="flex too small" else .3,"how":"springs"})
    if f=="ring excused as a ball": kinds["bearing_ball"]["flex"]=None; S=[dict(q,track="x",way="laid",because="x") if q["id"]=="b1b" else q for q in S]
    if f in ROWS: kinds["pad"]["squeezed"]=dict(free=12.5,gap=10 if f!="seal figures do not add up" else 11,mm=2.5,percent=20 if f!="seal percent is wrong" else 30,by="maker's sheet" if f!="seal row without a source" else "",between=["t/post","t/lid"])
    if f in("seal of another section","seal without a solid"):            # a row about a ring that no solid here stands for: the other section's business, or refused by name
        q=dict(squeezed=dict(free=12.5,gap=10,mm=2.5,percent=20,by="maker's sheet",between=["u/zpost","u/lid"] if f=="seal of another section" else ["t/post","t/lid"]),does="x",without="x",made=["bar"],size={"from":"assumed"},mass_g=None)
        if f=="seal without a solid": kinds["ring"]=q
        else:                                                              # the other section lies there too, but only t is judged
            u=box((300,-5,0),(310,5,10)).to_mesh(); np.savez(d+"/mesh/u.npz",**{"zpost:v":u.vert_properties[:,:3].astype("f4"),"zpost:n":u.vert_properties[:,:3].astype("f4"),"zpost:f":u.tri_verts.astype("i4")}); json.dump(dict(module="u",parts=[dict(id="zpost",name="zpost",mat="steel",group="shank",T=[I],vol_mm3=1000.),dict(id="ring",name="ring",mat="rubber",group="shank",T=[I],vol_mm3=9.)]),open(d+"/out/u.json","w")); q_=json.load(open(d+"/order/soft.json")); q_["soft"]["u"]={"rubber":["ring"]}; json.dump(q_,open(d+"/order/soft.json","w"))
            json.dump(dict(kinds={"ring":q,"zpost":dict(kinds["shaft"])},steps=[],fits=[dict(a="u/ring",b="u/zpost",kind="soft",max_mm3=60,why="pressed on",squeeze={"mm":.3,"by":"the maker"})]),open(d+"/order/u.json","w"))
    if f in COIL and COIL[f]: kinds["coil"]["flex"]=dict(mm=COIL[f][0],how="springs",coil=dict(free=2.4,solid=COIL[f][1]))
    if f=="kind without a row": kinds.pop("shaft")
    if f=="section unreadable": open(d+"/out/u.json","w").write("{")
    lift=lambda x:max(0.,92+70*sin(radians(x))-92.2-(1-cos(radians(x)))*0) if x>0 else 0.
    T=[[x,round(lift(x)*{"declared slide too short":.6,"declared slide runs ahead":1.2}.get(f,1.)+0.,3)] for x in range(-20,21)]
    mo={} if f not in BENDS else dict(motions={**({} if f=="declared slide not named" else {"plunger":dict(joint="ankle",kinds=["plunger"],axis=[0,0,1],table=T,pushed_by="t/toe",why="the toe pushes it up against its spring")}),"strap":dict(joint="ankle",kinds=["strap"],bends=True,why="a copper strap of thin leaves")})
    if f in("sound bend","sound listed soft","closed discs bite"):                            # the ankle's form, with two discs squeezed: one goes all the way with the plunger, the other half of it
        mo["motions"].pop("plunger"); up=T[-1][1]; hi=140+up/2 if f!="closed discs bite" else 102+up
        B=[box((60,-5,z),(70,5,z+2)).to_mesh() for z in(101+up,hi)]; np.savez(d+"/closed.npz",**{"disc_closed:v":np.array([q.vert_properties[:,:3] for q in B]),"disc_closed:f":B[0].tri_verts})
        q=json.load(open(d+"/out/t.json")); q["motion"]=dict(axis=[0,0,1],angle=[x for x,_ in T],slide=[y for _,y in T],share={"plunger":[1.],"disc":[1.,.5]},pushed_by={"plunger":"t/toe"},closed_discs=d+"/closed.npz"); json.dump(q,open(d+"/out/t.json","w"))
    if f in("sound bend","bent strap bites","bent strap has no shape"):   # the strap at 20 degrees: leaning clear of the shin, or into it
        q=box((-39.8,-3,130),(-38,3,150)) if f!="bent strap bites" else box((-45,-3,60),(-38,3,95)); q=q.to_mesh(); np.savez(d+"/strap.npz",**{"up:v":q.vert_properties[None,:,:3],"up:f":q.tri_verts}); mo["motions"]["strap"]["shapes"]=dict(file=d+"/strap.npz",at={"20":"up" if f!="bent strap has no shape" else "gone"})
    if f in STOPS and f!="stop nobody declared":
        mo["touches"]=[dict(a=["t/foot_stop","t/foot_stop_2"],b="t/shin_stop",joint="ankle" if f!="stop of the wrong joint" else "knee",**{"from":15. if f=="stop with too wide a window" else 18. if f=="stop the bend goes past" else 18.7,"by":20. if f!="stop the bend goes past" else 19.5},why="toes up, steel on steel"),
            dict(a="t/plate",b="t/brake" if f!="stop names no piece" else "t/brakes",along=[1,0,0],**{"from":.25,"by":.4},why="the plate closes on its brake"),dict(a="t/latch",b="t/post",turn=dict(at=[200,43,304],axis=[0,-1,0]),**{"from":.4,"by":.6},why="the latch rests on its post")]
    if f in BENDS: json.dump(dict(turns_from_deg={"t/leaf":30},**(dict(taken_by={"t/leaf":"t/taker"}) if f!="nobody takes the leaf along" else {})),open(d+"/leaves.json","w"))
    holds=[dict(held=["t/latch"],by="t/post",how="hook",out=[0,0,1],**({"spring":{"piece":"held","pushes":[-1 if f!="spring pushes the hook away" else 1,0,0]}} if f!="nobody says how the spring pushes" else {}))] if f in HOOK else [dict(held=["t/circlip"],by="t/housing",how="circlip",out=[0,0,1],spring=dict(pushes="outward",why="it was squeezed to go in"))] if f in RING and f!="nobody says what holds the circlip" else [dict(held=["t/shaft"],by="t/circlip",how="circlip",out=[0,0,1],reason="x",spring=dict(pushes="outward",why="it was squeezed to go in"))] if f in RING else []
    if f not in BENDS and f not in RING and f!="holder nobody declared": holds.append(dict(held=["t/circlip"],by="t/housing",how="circlip",out=[0,0,1],spring=dict(pushes="outward",why="it was squeezed to go in")) if f!="sound" else dict(by="t/circlip",nothing="a test: said to hold nothing"))
    json.dump(dict(mo,holds=holds,**({"soldered":{"mm":.03,"by":"the test"}} if f in CHIP else {}),kinds=kinds,steps=S,fits=F,tools={"cradle":{"solids":[{"box":[9.9,8,20],"at":[75.05,0,45]}]} if f!="cradle in the way" else {"solids":[{"box":[6,8,20],"at":[66,0,45]}]}}),open(d+"/order/t.json","w")); json.dump(dict(steps=[dict(do=s["id"]) for s in S if s["bench"]=="leg"]+([{"gap":"nobody has written this yet"}] if f=="gap in the main order" else [])),open(d+"/order/main.json","w"))
    if f not in("sound","worker killed") and SEED and os.path.exists(SEED+"/cache"): shutil.copy(SEED+"/cache",d+"/cache")
    if f=="worker killed":                                               # by hand, in the middle: the run must end, and with no verdict
        import signal,time; p=subprocess.Popen([sys.executable,PROVE,"all","-v","-j","2","--out",d+"/out","--mesh",d+"/mesh","--order",d+"/order","--cache",d+"/cache"],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True); t0=time.time(); hit=0
        while p.poll() is None and not hit and time.time()-t0<LIMIT:
            for c in open(f"/proc/{p.pid}/task/{p.pid}/children").read().split():
                try: os.kill(int(c),signal.SIGKILL); hit=1; break
                except OSError: pass
            time.sleep(.002)
        try: o,e=p.communicate(timeout=LIMIT)
        except subprocess.TimeoutExpired: p.kill(); p.communicate(); return None
        return subprocess.CompletedProcess([],p.returncode if hit else -99,o,e)
    r=subprocess.run([sys.executable,PROVE,*(["--moving"] if f in BENDS else ["--loose"] if f in CHIP[:2] else ["t"] if f=="seal of another section" else ["all"]),"-v","-j","1","--out",d+"/out","--mesh",d+"/mesh","--order",d+"/order","--cache",d+"/cache"],capture_output=True,text=True,timeout=LIMIT)
    if f=="sound" and SEED: shutil.copy(d+"/cache",SEED+"/cache")
    return r
#        fault                      sort it must be refused as, and what the line must name
FAULTS={"shoulder below":("BLOCKED","m5: t/shaft"),"circlip before bearing":("BLOCKED","m3: bench:bearing"),"no key room":("TOOL","m7: torque driver 2.5 at t/screw_m3[0]"),"key cannot turn":("TOOL","cannot turn 60 degrees"),
"piece forgotten":("MISSING","t/screw_m3[3] arrives 0 times"),"piece twice":("TWICE","t/screw_m3[0] arrives 2 times"),"two in one place":("SHARE SPACE","t/bearing_ball | t/bearing_ball"),"cover before shaft":("BLOCKED","m5: t/shaft"),
"no hole":("BLOCKED","the hole for this thread is missing"),"fit too small":("SHARE SPACE","declared thread up to 5"),"fit not declared":("SHARE SPACE","not declared"),"thread pushed straight":("BLOCKED","does not turn"),"reason missing":("NO REASON","m4"),
"nothing holds it":("FLOATS","b1b: touches nothing"),"floating ball":("FLOATS","t/bearing_ball"),"thin wall far away":("BLOCKED","m5: t/shaft"),"open mesh":("UNJUDGED","t/shaft"),"hole 1 mm too shallow":("BLOCKED","m22: t/lug_screw"),"thin wall under the thread":("BLOCKED","m22: t/lug_screw"),"wire under the screw":("BLOCKED","m22: t/lug_screw"),"ledge bites 0.12 d":("BLOCKED","m22: t/lug_screw"),"ledge bites 0.1 d":("BLOCKED","m22: t/lug_screw"),"pin hole 0.3 too small":("BLOCKED","m21: t/lug_pin"),
"ball called bent":("STIFF","b2: t/bearing_ball[0] is steel and cannot be 'bent'"),"ring excused as a ball":("STIFF","b1b: t/bearing_inner: only balls"),"ring hits a ball":("BLOCKED","b2c: t/bearing_inner slides"),"ring not moved far enough":("BLOCKED","b2.4: t/bearing_ball[4]"),"ring left beside its place":("NOT IN PLACE","t/bearing_inner"),"flex too small":("BLOCKED","m4: t/circlip"),"gap in the main order":("GAP","nobody has written this yet"),
"nut pushed straight":("BLOCKED","n2: t/nut"),"nut with a wrong lead":("BLOCKED","n3: t/nut screws"),"nut turned the wrong way":("BLOCKED","n3: t/nut screws"),
"turned home sideways":("TURNED HOME","c3: t/cap_screw: turned home beside its own axis"),"no declared partner":("TURNED HOME","c3: t/cap_screw: only a screw with a declared"),"neighbour in the stroke":("BLOCKED","c3: t/cap_screw slides"),"piece onto a proud screw":("BLOCKED","c2b: t/strip"),"hold ends too early":("FLOATS","t/nut"),"two nuts need opposite turns":("MOTION REFUSED","no one way of turning it"),"iron shut out":("TOOL","iron does not reach t/joint where it is made"),"cuff turned along":("BLOCKED","m13: bench:arm swings"),"arm strikes the cuff that stays":("BLOCKED","strikes t/cuff"),"soft cuff stays, not tied back":("BLOCKED","strikes t/cuff"),"cuff stays for no reason":("RECORD","stays needs pieces"),"stiff link shut in":("STIFF","t/link in it is stiff and has no straight way in"),"thin arm through the spring":("TAILS","is pressed 0.90 mm together, its row lets it give 0.5"),"spring pressed beyond its row":("TAILS","is pressed 0.90 mm together, its row lets it give 0.5"),"spring shorter than solid":("TAILS","is steel: only soft things"),"spring without a row":("TAILS","is steel: only soft things"),"hook stands 0.2 deep":("HOLDS","stands only 0.20 mm behind it"),"hook misses":("HOLDS","strikes nothing"),"spring pushes the hook away":("HOLDS","its spring pushes it away"),"nobody says how the spring pushes":("HOLDS","lacks spring"),"circlip out of its groove":("HOLDS","strikes nothing"),"circlip hardly in its groove":("HOLDS","mm behind it"),"nobody says what holds the circlip":("HOLDS","and what holds t/circlip itself"),"seal figures do not add up":("SQUEEZE","free size 12.5 less gap 11 is 1.50, not the 2.5"),"seal percent is wrong":("SQUEEZE","is 20 percent, not 30"),"seal misses one face":("SQUEEZE","does not touch t/lid by 0.20 mm"),"seal row without a source":("SQUEEZE","needs by"),"squeeze nobody declared":("SQUEEZE","is drawn squeezed 0.30 mm deep, and nobody says"),"pad drawn too deep":("SQUEEZE","is drawn squeezed 0.90 mm deep, but the maker says 0.3"),"pad not squeezed at all":("SQUEEZE","is drawn squeezed 0.00 mm deep, but the maker says 0.3"),"captive screw never home":("NOT IN PLACE","t/cap_screw"),"captive screw held for nothing":("NOT IN PLACE","t/cap_screw"),"key has no room half way out":("TOOL","half way in: the key cannot turn"),"no two fingers at a deep screw":("TOOL","no two fingertips reach"),"key has no room at the end":("TOOL","c3: hex key 2.5 at t/cap_screw (turned home): the key cannot turn"),
"section unreadable":("SECTION MISSING","v2/out/u.json"),"stale list":("MESH","housing"),"kind without a row":("RECORD","kind shaft has no row"),"hard thing tied back":("TAILS","t/cover"),"bench never used":("BENCH","bench 'arm' never goes"),
"cradle left inside":("TOOL LEFT INSIDE","cradle"),"swing not undone":("NOT IN PLACE","t/arm"),"swing strikes":("BLOCKED","m13: bench:arm swings -8.5 degrees"),"cradle in the way":("BLOCKED","m12: tool/cradle"),
"bent knee strikes":("","at knee"),"bent ankle strikes":("","t/heel | t/shin"),"stiff nylon strikes":("","t/heel | t/shin"),"rubber not on the soft list":("","t/heel | t/shin"),"soft without a reason":("","t/heel | t/shin"),"soft of another material":("","t/heel | t/shin"),"nylon ball called bent":("STIFF","b2: t/bearing_ball[0] is nylon and cannot be 'bent'"),"strikes only with both bent":("","t/foot_peg | t/thigh_peg"),"thin wire through a thin pin":("","t/pin_end | t/wire_end"),"stop strikes too early":("","strikes t/shin_stop too early"),"stop is never met":("","t/foot_stop has not met it by 20 degrees of the ankle"),"second piece never meets its stop":("","t/foot_stop_2 has not met it by 20"),"stop with too wide a window":("","is a window of 5 degrees"),"stop the bend goes past":("","a stop it goes past is none"),"stop nobody declared":("","t/foot_stop | t/shin_stop"),
"slide meets its stop too early":("","t/plate strikes t/brake too early"),"slide never meets its stop":("","t/plate has not met it by 0.4 mm"),"turned latch never meets its stop":("","t/latch has not met it by 0.6 degrees"),"stop names no piece":("","b: no such piece t/brakes"),"stop of the wrong joint":("","the knee alone does not move t/foot_stop and t/shin_stop"),
"strikes between two degrees":("","t/foot_hair | t/shin_hair"),"nobody takes the leaf along":("OPEN POINT","t: nothing is named that takes leaf"),"the taker does not touch":("MOTION REFUSED","t/taker does not touch t/leaf"),"leaf strikes after it starts":("","t/leaf | t/leaf_stop"),"declared slide too short":("","t/plunger"),"declared slide runs ahead":("MOTION REFUSED","runs ahead"),"declared slide not named":("","t/plunger"),"closed discs bite":("","ankle, closed,"),"bent strap bites":("","ankle, bent,"),"bent strap has no shape":("MOTION REFUSED","gone")}
def judge(f):
    """(ok, line). A case that does not end in time has no answer: neither a fault found nor a pass"""
    r=run(f)
    if r is None: return None,f"after {LIMIT:g} s, says nothing either way: {f}"
    t=r.stdout
    if f=="thin thread": hit=next((q for q in t.split("\n") if "t/lug_screw in t/lug: " in q and "limit 0.33" in q),None); ok=r.returncode==0 and "BITES INSIDE THE ALLOWANCE 1" in t and hit is not None; return ok,"thin thread passes, and its bite is printed: "+(hit.strip() if ok else "NO\n"+t[-3000:]+r.stderr[-2000:])
    if f=="sound ball screw": ok=r.returncode==0 and "\nPROVEN" in t and "TURNED WITH ITS NUT: adrive/screw, right-hand" in t; return ok,"sound ball screw passes, turned one way" if ok else "sound ball screw REFUSED\n"+t[-3000:]+r.stderr[-2000:]
    if f=="pad not squeezed at all" and "MAY SEAL NOTHING" in t: return False,"a declared squeeze is listed as undeclared"
    if f in CHIP[:2]: ok=("SOLDERED TO NOTHING: 1 pieces" in t and "t/chip x1" in t) if f=="chip beside its pad" else ("SOLDERED TO NOTHING" not in t and ", 1 lie on metal" in t and "t/chip x" not in t); return ok,f+(": told apart" if ok else ": NOT TOLD APART\n"+t[-2500:]+r.stderr[-1500:])
    if f in CHIP: ok=r.returncode==0 and ("s2 t/chip along" in t)==(f=="way found") and "s1 t/land along" not in t and ("s2: soldered, t/chip" in t)==(f!="way found"); return ok,f+(": counted "+("as found" if f=="way found" else "as not judged") if ok else ": WRONG\n"+t[-3000:]+r.stderr[-1500:])
    if f=="stiff link has a way": ok=r.returncode==0 and "s3: bent, bench:strap" in t; return ok,f+(": passes, not judged" if ok else ": WRONG\n"+t[-3000:]+r.stderr[-1500:])
    if f=="worker killed": ok=r.returncode==3 and "NO VERDICT: a worker process was killed" in t and "PROVEN" not in t; return ok,f+(": no verdict, and it says so" if ok else f": WRONG, ended {r.returncode}\n"+t[-2500:]+r.stderr[-1500:])
    if f==IRON[2]: ok=r.returncode==1 and "OPEN POINT, not proven: 1 pieces are soldered or poured" in t and ": s3\n" in t; return ok,f+(": left open" if ok else ": NOT CAUGHT\n"+t[-2500:])
    if f==IRON[0]: ok=r.returncode==0 and "THE TOOL REACHES IT: 1 joints" in t; return ok,f+(": counted" if ok else ": WRONG\n"+t[-3000:]+r.stderr[-1500:])
    if f=="seal of another section": ok="Traceback" not in r.stderr and r.returncode in(0,1) and "t/ring" not in t and "u/ring" not in t and "moves" in t; return ok,f+(": left to its owner" if ok else ": WRONG\n"+t[-3000:]+r.stderr[-1500:])
    if f=="seal without a solid": ok=r.returncode==1 and "Traceback" not in r.stderr and "t/ring" in t; return ok,f+(": refused by name: "+next(q for q in t.split("\n") if "t/ring" in q).strip()[:120] if ok else ": WRONG\n"+t[-3000:]+r.stderr[-1500:])
    if f=="holder nobody declared": ok=r.returncode==1 and "OPEN POINT, not proven: 1 kinds hold something" in t and "NOT PROVEN" in t; return ok,f+(": left open" if ok else ": NOT CAUGHT\n"+t[-2500:])
    if f=="rubber without a row": ok="MAY SEAL NOTHING: 1 rubber kinds" in t and "t/pad" in t.split("MAY SEAL NOTHING",1)[1].split("\n")[0]; return ok,f+(": listed as one that may seal nothing" if ok else ": NOT LISTED\n"+t[-2000:]+r.stderr[-1500:])
    if f.startswith("sound"): ok=r.returncode==0 and "\nPROVEN" in t; ok&=f!="sound bend" or ("DECLARED MOTION" in t and "closed shape their owner drew" in t and "JUDGED ONLY AT 20 DEGREES" in t and "v2/leaves.json: t/leaf stand still until" in t); ok&=f!="sound stops" or t.count("STOP PROVEN: ")==3; return ok,f"{f} assembly passes" if ok else f"{f} assembly REFUSED\n"+t[-3000:]+r.stderr[-2000:]
    if f in ROUND:
        q=next((q for q in t.split("\n") if " mm3 at " in q and "t/pin | t/sleeve" in q),""); v=float(q.split()[0]) if q else 0.; no=r.returncode==1 and "NOT PROVEN" in t and "[NOT LOOKED AT FINER]" in q and "0 were only the mesh and are gone" in t
        ok={"flats only":r.returncode==0 and "\nPROVEN" in t and not q and "1 were only the mesh and are gone, 0 stay" in t,"true bite of 0.3 mm3":r.returncode==1 and "[stays with finer meshes]" in q and .25<v<.36 and "0 were only the mesh and are gone, 1 stay" in t,
            "small bite, drawing changed since":no and "BUILD FIRST, THEN JUDGE AGAIN: t: " in t and "looked at finer; that says nothing against the shapes: sleeve" in t,"small bite, script does not run":no and "drew nothing" in t}[f]; return ok,f"{f}: "+((q.strip() or "gone with finer meshes, passes") if ok else "WRONG\n"+t[-3000:]+r.stderr[-2000:])
    sort,line=FAULTS[f]; rows=[]
    if f=="section unreadable": rows=[q for q in t.split("\n") if q.startswith(sort)]
    elif f in(*BENDS,*SCREW): rows=[q for q in t.split("\n") if " mm3 at " in q or q.startswith(("MOTION REFUSED","STOP REFUSED","OPEN POINT"))]
    elif "\n"+sort+" " in t:
        for q in t.split("\n"+sort+" ",1)[1].split("\n")[1:]:
            if not q.startswith("  "): break
            rows.append(q)
    hit=next((q for q in rows if line in q),None); ok=r.returncode==1 and hit is not None; return ok,f"{f}: "+(hit.strip()[:170] if ok else "NOT CAUGHT\n"+t[-2500:]+r.stderr[-2000:])
if __name__=="__main__":
    import argparse; from concurrent.futures import ThreadPoolExecutor,as_completed
    A=argparse.ArgumentParser(); A.add_argument("-j",type=int,default=3); A.add_argument("-t",type=float,default=120,help="seconds one case may take"); A.add_argument("case",nargs="*"); a=A.parse_args(); LIMIT=a.t; C=a.case or ["sound","sound stops","sound bend","sound captive",*CHIP,IRON[0],IRON[2],STRAP[0],CUFF[0],CUFF[4],"holder nobody declared","seal of another section","seal without a solid","worker killed","sound spring pressed","sound spring pressed at a slant","sound hook","sound circlip in its groove","sound seal row","rubber without a row","sound squeezed pad","sound listed soft","sound ball screw","sound held through a swing","thin thread",*ROUND,*FAULTS]; bad=n0=0
    import hashlib; h=lambda:" ".join(f"{os.path.basename(q)} {hashlib.sha256(open(q,'rb').read()).hexdigest()[:12]}" for q in(PROVE,os.path.abspath(__file__))); v=h(); print("version:",v,flush=True)
    WORD={True:"ok  ",False:"FAIL",None:"NO ANSWER"}; lost=0; SEED=tempfile.mkdtemp(prefix="prove-")                               # the sound assembly goes first; the others start from its verdicts (kept by shape and place, so a planted fault is judged anew)
    if "sound" in C and len(C)>1: C.remove("sound"); ok,line=judge("sound"); bad+=ok is False; lost+=ok is None; n0=1; print(WORD[ok],line,flush=True)
    with ThreadPoolExecutor(a.j) as pool:                                # each case is its own program with its own cache
        T={pool.submit(judge,f):f for f in C}
        for q in as_completed(T): ok,line=q.result(); bad+=ok is False; lost+=ok is None; print(WORD[ok],line,flush=True)
    if h()!=v: bad+=1; print("FAIL the program or this test was changed while the cases ran: run it again")
    shutil.rmtree(SEED,ignore_errors=True); print(f"{len(C)+n0} cases, {bad} wrong"+(f", {lost} without an answer (out of time): no pass" if lost else "")); sys.exit(1 if bad else 3 if lost else 0)
