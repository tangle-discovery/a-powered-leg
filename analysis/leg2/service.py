"""python analysis/leg2/service.py [steps.json of a run of order/farm.sh]     the yearly service of both drives: drive out, ribbon on, drive in. A second; writes order/service-drives.json
Nothing is invented here: the way out is the leg's own order (order/main.json) read backwards from its last step to the step that brought the drive, the way in is the same steps forwards.
So it is proven exactly as far as those steps are proven, both ways, by order/prove.py; the refusals of the run given are copied in by name. Nothing was built, no time was measured."""
import json,os,sys,re,collections
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); O=R+"/order/"; MODS="adrive ankle battery boards covers foot frame kdrive knee loom socket spring".split()
A={}
for m in MODS:
    J=json.load(open(O+m+".json")); [A.__setitem__(q["id"],q) for q in J["steps"]]
MAIN=[]
for q in json.load(open(O+"main.json"))["steps"]:
    a,_,b=q["do"].partition(".."); I=list(A); MAIN+=I[I.index(a):I.index(b)+1] if b else [a]
RUN=json.load(open(sys.argv[1])) if len(sys.argv)>1 else None
def pieces(l): return sum((lambda k:int(k[2])-int(k[1]) if k else 1)(re.search(r"\[(\d+):(\d+)\]",x)) for x in l)
def way(first,ends):
    S=MAIN[MAIN.index(first):]; T=collections.OrderedDict(); bad=[]
    for i in S:
        q=A[i]; t=q.get("tool"); n=t["name"] if isinstance(t,dict) else None
        if n: T[n]=T.get(n,0)+pieces(q.get("add") or ([q["move"]] if isinstance(q.get("move"),str) else q.get("move") or []))
    if RUN: bad=[r for r in RUN["steps"]["refusals"] if any(re.search(r"\b"+re.escape(i)+r"(?![0-9a-z])",r["step"]+" "+r["text"]) for i in S)]
    new=[x for i in S for x in A[i].get("add",[]) if re.search(r"circlip|fork_clip|set_paint|pack_pad|nut_lock|air_wall_foam",x)]
    return dict(out=S[::-1],ribbon=ends,back=S,steps_each_way=len(S),tools={k:dict(times=v) for k,v in T.items()},put_in_new=new,
        proof=dict(run=RUN and os.path.basename(os.path.dirname(os.path.abspath(sys.argv[1]))),whole_leg=RUN and RUN["steps"]["whole_leg"],refusals=bad,passed_both_ways=bool(RUN and RUN["steps"]["whole_leg"] and not bad),rule="counts as proven only when a whole run of the leg names none of these steps, and the ribbon's own steps are in it"))
def grease():
    """what is done with both side frames standing: only what the holes reach"""
    return dict(name="new grease through the holes, the leg's frame standing",interval="every 6 months at first, every 12 when two samples of old grease in a row came out clean: our choice between makers' figures that differ widely (analysis/leg2/grease.json)",
        state="needle ways tried on the solids of the drives, not a proof of the whole order",rule="Wearer out of the socket, leg lying, battery out, calf cover off. While the rear wall is off the leg must bear no weight.",
        where=dict(knee_nut="hole in the neck, z 415, looks to the rear above the wall: knee bent by 3.8 degrees, then the nut's hole stands behind it",knee_bearings="z 319, straight from the rear through the 5 mm hole in the wall (z 318.9)",ankle_bearings="z 214, from the rear, 22 degrees to the right, through the wall's second hole (z 219.5)",ankle_nut="z 181, through the neck's window, from the rear and 42 degrees to the right: rear wall off"),
        also=["heel spool: order/service-heel.json; its owner sets the interval by weight","ball rings: push and pull at each drive by hand; new they have at most .028 mm of play","brake lining: not opened; the drive tests it at every switch-on, a worn lining needs more current to pull in (braketest.json)"])
RIBBON=["measure and write down: three pairs of phases at each block","covers of the lugs off, three M2 out, clamp off, old ribbon off, at the drive and at the right frame","new ribbon: its bends laid on the block's nose, clamp first, lugs after it, each lug on the only screw it reaches","three M2 tightened, spring washers, a paint line over each head; the three readings again: equal among each other","swing the drive through its travel by hand: the ribbon must not touch a neighbour"]
NOT=[dict(way="new ribbon with both side frames standing",why="the ribbon itself can be drawn round after the old one (analysis/leg2/ribbon_way.py, a stiff sleeve set down at single places), but the key does not reach the screws: the right frame's rim stands before them. Notches in it would cost strength, so the frame stays whole"),
    dict(way="ribbon and block as one cartridge",why="the block's terminals carry the motor's leads, soldered in, and its screws are turned from the side, where the right frame stands. Pressed contacts for 14 A, shaken for years: no maker's sheet found that says so"),
    dict(way="both drives out to the rear",why="knee: the trunnion stubs are one piece with the drive and stand in both frames. Ankle: 55 wide, between bare plates only 54.7 to 58.6 below z 200, less between the wall's ledges")]
def main():
    has=all(any(q["id"]=="ribbon_block" for q in json.load(open(R+f"/v2/out/{m}.json"))["parts"]) for m in("kdrive","adrive"))
    rib=lambda z:dict(steps="the ribbon's own steps in order/loom.json, backwards and forwards",what=RIBBON,place=z); years={k:dict(ankle=v["ankle"]["out_after_years"],knee=v["knee"]["out_after_years"]) for k,v in json.load(open(R+"/analysis/leg2/grease.json"))["screw_life"]["by_kg"].items()}
    out=dict(about="Made by analysis/leg2/service.py. Drawn and computed, never done on a real leg.",grease=grease(),interval_test="analysis/leg2/flextest.json: the bending test that could make every year every third year; not run",not_possible=NOT,
        service=dict(name="drive out, ribbon on, drive in",state="as drawn" if has else "the way of the drives is as drawn. All that is said of ribbons here is for a later leg: this one has round leads with a plug at each motor",interval="every year, for the ribbons: their life is assumed, not tested" if has else "not known: nobody knows how long the round leads last",year_the_drives_need_new_screws=dict(why="steel, not grease: after these years one ball screw in 20 has pitted (computed)",years_by_kg=years),same_visit=["thrust discs of the trunnions: old grease off, new on, a pea's half each, none on the ball rings beside them","ball rings: their inner halves are glued on stub and pin. The left frame is warmed there and drawn off evenly, then the drive is lifted out of the warmed right frame; the outer halves stay in the frames, a new film goes on when the drive comes back. Not tried"],who="a workshop, not the wearer",minutes=None,time="left to a workshop: nobody has done it, so no time is given",
            both_at_once="The two drives go in one straight after the other, before the left frame. Whoever has one out has the other nearly free: both ribbons are changed.",
            why_so_long="The drive's way, not the ribbon's. The ribbon lies between the drive and the right frame, and the drive comes out only to the left. For the drive the left frame must come off, and before it all that sits on both frames: covers, battery, boards, foot, both joints' shafts."),
        ankle=way("adrive.900",rib("right of the ankle drive")),knee=way("kdrive.900",rib("right of the knee drive")),
        if_a_ribbon_tears_at_home=dict(means="The leg stays off. A torn ribbon cannot be mended at home, and the leg must not be walked on with it.",signs="knee: the motor gives no push or jerks; ankle: no push at the toes"))
    json.dump(out,open(O+"service-drives.json","w"),indent=1)
    for j in("ankle","knee"):
        q=out[j]; print(j,q["steps_each_way"],"steps each way,",len(q["tools"]),"tools,",len(q["put_in_new"]),"to put in new; refused:",len(q["proof"]["refusals"]),"passed both ways:",q["proof"]["passed_both_ways"])
        for r in q["proof"]["refusals"][:20]: print("  ",r["section"],r["step"],r["sort"],r["text"][:170])
main()
