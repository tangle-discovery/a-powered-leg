"""Both drive stages on one ribbed block between them: W/K, Pa and the boards' temperatures.   python analysis/leg2/sandwich.py -> sandwich.json
Block 54 wide, 46 along the air, ribs 8 deep and 1 thick, touching both plates. Hand formulas for laminar flow with entry length; the rest of the way is not in the Pa. Boards by shin_field.run: 80 kg, losses x 1.45, air 35 C, inside air 60 C and frame 77 C as there; one plate temperature for both stages."""
import json
from pathlib import Path
from air_ways import ribs,take
import shin_field as S
def main():
    L=S.loads(80); o={}
    for p in(3.,4.):
        for q in(.3,.45,.6,1.3):
            u,P=ribs(q/1e3,.054,.046,8.,p); w=take(q/1e3,u); r=S.run(L,82,.006,35,True,fan=max(0.,w-.054)); o[f"pitch {p:g}, {q} l/s"]=dict(W_K=round(w,2),Pa=round(P,1),**{k:r[k] for k in("level","floors_3","floors_10")}); print(p,q,o[f"pitch {p:g}, {q} l/s"],flush=True)
    Path(__file__).with_name("sandwich.json").write_text(json.dumps(o,indent=1))
if __name__=="__main__": main()
