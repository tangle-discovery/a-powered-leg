"""The knee motor's can stands a few mm behind the pack's foot: how much warmer does it make the cells?   python analysis/leg2/pack_neighbour.py -> pack_neighbour.json
Two plates with air between, no flow in the gap (worst) or the leg's air drawn through it. Hand sum, steady; area, gaps, pack's film and the split to the nearest cell are assumed."""
import json; from pathlib import Path
SB=5.67e-8; K=.028
def run(can,air,gap,A=.06*.045,Ap=.045,hp=8.,eps=.8,swept=False,own=1.5):
    """can and air C; gap mm; A area that faces the can; Ap, hp pack's skin and film; own: the cells' own loss W"""
    Tc=can+273.15; Tw=Ta=air+273.15; e=1/(2/eps-1)
    for _ in range(200):
        hr=e*SB*(Tc*Tc+Tw*Tw)*(Tc+Tw); q=A*(hr*(Tc-Tw)+(K/(gap/1e3)*(Tc-Tw) if not swept else 0.)); mean=Ta+(q+own)/(Ap*hp); near=mean+q*2.6       # 2.6 K/W: nylon wall 1.15, air 0.25 and half a cell round, about 27 cm2 (assumed)
        Tw=.5*Tw+.5*(near+0.)
    return dict(heat_W=round(q,2),pack_mean_C=round(mean-273.15,1),nearest_cell_C=round(near-273.15,1),without_can_C=round(air+own/(Ap*hp),1))
o={f"can {c} C, inside air {a} C, gap {g} mm, {'air drawn through' if s else 'air stands'}":run(c,a,g,swept=s) for c,a in((90,45),(90,40),(75,40)) for g in(2,5) for s in(False,True) if not(s and g==2)}
Path(__file__).with_name("pack_neighbour.json").write_text(json.dumps(o,indent=1)); [print(k,v) for k,v in o.items()]
