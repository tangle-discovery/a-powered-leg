"""python analysis/leg2/leadtrade.py     more travel per motor turn, or a shorter lever: what it gives in speed and costs in moment and copper heat. Star motors, windings 90 C, NO current against the magnets (possible, off by default in the board, not tried). About a minute. Writes leadtrade.json."""
import sys,os,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import numpy as np, drive as D
D.A["weaken"]=0.; C=D.cases(); o=dict(note="gives/asks at the worst instant, Nm; weakening not counted",rows=[]); G=D.geometry()
def cell(z,j): q=D.gap(z,j); return dict(gives=round(abs(q["gives_Nm"]),1),asks=round(abs(q["asks_Nm"]),1),why=q["why"],short_ms=round(q["short_ms"]))
def row(j,name,g,names):
    r=dict(joint=j,change=name)
    for n in names:
        for kg in(80,100):
            for ch in(60,10): z=D.run(C[n],kg,ch,90.,90.,"star-parallel",**{"g"+j[0]:g}); r[f"{n} {kg} kg {ch} %"]=cell(z,j); (ch==60) and r.setdefault("copper_W",{}).update({f"{n} {kg} kg":round(D.mean(z[j]["Pcu"]),1)})
    r["still_Nm"]=round(float(D.still(j,60. if j=="knee" else 0.,wiring="star-parallel",g=g)[0]),1); return r
if __name__=="__main__":
    for j,names in(("ankle",("level_1.25","level_1.6")),("knee",("level_1.25","stair_up"))):
        for k in(.9,1.,1.1,1.2,1.25,1.3): o["rows"].append(dict(row(j,f"lead {4*k:g} mm",dict(lead_mm=4*k),names),screw_force_factor=1.))
        for k in(1.1,1.2,1.3): o["rows"].append(dict(row(j,f"lever 1/{k:g}",dict(crank_mm=G[j]["crank_mm"]/k),names),screw_force_factor=k))
    json.dump(o,open(H+"/leadtrade.json","w"),indent=1)
    for r in o["rows"]: print(r["joint"],r["change"],"| still",r["still_Nm"],"| Cu W",r["copper_W"]," | ".join(f"{k}: {v['gives']}/{v['asks']} {v['why']} {v['short_ms']}ms" for k,v in r.items() if isinstance(v,dict) and "gives" in v))
