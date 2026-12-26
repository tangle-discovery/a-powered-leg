"""What each part's own process leaves on its skin, read from the order records ('made'), so that no mark is painted by hand.
  python renders/marks.py [part ...]     prints the table, or the parts named
turn, mill, grind, roll: how strongly the lines of that process still show, 0 to 1. Later steps wear them down: tumbling, blasting, polishing, thick paint.
blast: the dull skin of glass beads. mould: a parting line stands round the part. oil: a film stays on it. dust: it touches the ground.
peen: fine shot has hammered the whole skin: no line is left under the coat, and faces cut afterwards are bright and show the cutter."""
import json,os,re,sys
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KEYS="turn mill grind roll blast mould oil dust peen".split()
METAL=re.compile(r"^(al_|steel|ti$|brass|bronze|copper_bar|magnet|nickel|paint_orange|laminations)")
CUT=dict(turn=r"\bturned\b(?! over)|\bturning\b",mill=r"\bmill(ed|ing)?\b|\bfaced\b",grind=r"\bground\b|\bhoned\b|\bgrinding\b",roll=r"\bpunched\b|\bstamped\b|\bstrip\b|\bsheet\b|cold drawn|\bdrawn\b(?! as)")
SOFTER=((r"\btumbl",.45),(r"\bdrum\b",.6),(r"(?<!without )(?<!not )blast",.12),(r"polish",.25),(r"zinc|nickel.?plat|plated",.6),(r"powder.?coat|paint",.1))
def marks(part,made,mat):
    """made: the steps in their order. Every cutting step leaves its lines; grinding removes the lines before it; the later finishing steps soften all that are there."""
    v=dict.fromkeys(KEYS,0.)
    for step in made or []:
        t=step.lower()
        if METAL.match(mat):
            for k,w in CUT.items():
                if not re.search(w,t) or re.search(r"tool|plug milled|mould",t): continue
                if k=="grind":                                 # only the seats are ground on many parts: the rest keeps the lathe's lines, at half strength
                    f=.4 if re.search(r"seat|journal|race|bore",t) else .1; v["turn"]*=f; v["mill"]*=f; v["roll"]=0.
                elif k in("turn","mill"): v["roll"]=0.
                v[k]=1.
            if re.search(r"(?<!without )(?<!not )\bpeen(ed|ing)\b",t):
                for k in("turn","mill","grind","roll","blast"): v[k]=0.
                v["peen"]=1.; continue
            if v["peen"] and re.search(r"\bcut (last|after)|\bbright\b",t): v["mill"]=1.      # only the bare faces show it: under the coat the shader leaves lines out where shot has been
            for w,f in SOFTER:
                if re.search(w,t):
                    for k in("turn","mill","grind","roll"): v[k]*=f
                    if f==.12: v["blast"]=1.
        elif re.search(r"mould(ed|ing)\b|vulcanis|shot into|pressed in a (hot )?mould",t) and not re.search(r"plug milled|glass-fibre mould",t) and re.search(r"plastic|nylon|rubber|silicone|ptfe|foam|chip|nickel|paint",mat): v["mould"]=1.
        if re.search(r"\boiled\b|\boil\b|\bgreas",t): v["oil"]=1.
    if re.search(r"^(ball|roller|needle|nut_race|screw_shaft)|ball_?screw|roller_?screw|_race|_ball(s|_|$)",part) and mat.startswith("steel"): v["oil"]=1.      # what rolls runs in grease; the records of drive and bearing name it as its own item
    if re.search(r"^(outsole|tread|heel_pad|midsole)",part): v["dust"]=1.
    if re.search(r"(^|_)ball(s|_return)?$|^needle$|^roller$",part) and mat.startswith("steel"): v["grind"]=0.      # lapped: no line is left
    return v
def table(js=R+"/v2/out",order=R+"/order",mods="socket knee kdrive adrive spring ankle foot battery boards frame covers loom".split()):
    T={}
    for m in mods:
        if not(os.path.exists(f"{js}/{m}.json") and os.path.exists(f"{order}/{m}.json")): continue
        K=json.load(open(f"{order}/{m}.json")).get("kinds",{})
        for p in json.load(open(f"{js}/{m}.json"))["parts"]: T[m,p["id"]]=marks(p["id"],(K.get(p.get("kind") or p["id"]) or {}).get("made"),p["mat"])
    return T
if __name__=="__main__":
    T=table(); want=sys.argv[1:]
    for (m,i),v in T.items():
        if any(w in i for w in want): print(f"{m}/{i}:"," ".join(f"{k} {x:.2f}" for k,x in v.items() if x))
    if not want: print(len(T),"parts;",", ".join(f"{k}: {sum(v[k]>0 for v in T.values())}" for k in KEYS),"; none:",sum(not any(v.values()) for v in T.values()))
