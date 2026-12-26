"""Where the old leg's 99 Nm on the evening stair comes from: the old sum and ours made equal, step by step.
python old_knee.py            old_knee.json, half a minute
python old_knee.py --check    the stored file again
100 kg, stairs up, 10 % charge, both in star, no board limit, the instant the stair asks most of the knee. Old: old_leg.json, kept numbers. Ours: drive.py. The needles' rubbing is a formula (drives' owner), nobody has measured it: first on the bench. Computed, nothing built."""
import sys,json
import numpy as np
import leg
from leg import HERE
OLD=json.load(open(HERE+"/old_leg.json"))["knee_on_the_evening_stair_in_star"]          # the earlier leg's own sum, kept as numbers; its program: commit named in that file
def ours(t,**kw):
    import drive as D,evening as V
    keep=dict(D.A); D.A.update(kw)
    try: z=D.run(V.CASES["stair_up"],100,10,*t,V.STAR)
    finally: D.A.clear(); D.A.update(keep)
    k=z["knee"]; i=int(np.argmax(k["ask"])); g=D.geometry()["knee"]; return dict(gives_Nm=float(k["give"][i]),asked_Nm=float(k["ask"][i]),knee_deg=float(k["deg"][i]),lever_mm=float(abs(k["arm"][i]))*1000,crank_mm=float(g["crank_mm"]),lead_mm=float(g["lead_mm"]),volt=float(z["V"][i]))
def main():
    a=OLD; w=(72.,105.); b=ours(w,needle=1e-12); c=ours(w); d=ours((104.,104.)); f=lambda x:round(x,1)
    return dict(made_from=leg.fingerprint(),kind="computed",case="100 kg, stairs up, 10 % charge, star, no board limit",old_sum=a,ours_made_equal=b,ours_with_the_needles=c,ours_with_the_needles_and_warm_windings=d,the_two_sums_differ_by_Nm=f(b["gives_Nm"]-a["gives_Nm"]),needles_cost_Nm=f(b["gives_Nm"]-c["gives_Nm"]),warmer_windings_cost_Nm=f(c["gives_Nm"]-d["gives_Nm"]),measure_first="rubbing of the thrust needles at the screw under load, and of the whole drive turned by hand and at speed")
def check():
    F=json.load(open(HERE+"/old_knee.json")); a=main(); bad=[]
    for ok,x in((F["made_from"]==a["made_from"],"old_knee.json is from the solids as they are now"),(abs(a["the_two_sums_differ_by_Nm"])<1,f"made equal, the two sums differ by {a['the_two_sums_differ_by_Nm']} Nm"),(abs(a["old_sum"]["lever_mm"]-a["ours_made_equal"]["lever_mm"])<.1,"same lever"),(abs(F["needles_cost_Nm"]-a["needles_cost_Nm"])<.2,"needles as stored")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/old_knee.json","w"),indent=1,default=float)
    for k,v in o.items():
        if isinstance(v,dict): print(f"{k:42s} {v['gives_Nm']:6.1f} of {v['asked_Nm']:.1f} Nm | lever {v['lever_mm']:.1f} mm, crank {v['crank_mm']:.1f}, lead {v['lead_mm']:.1f}, {v['volt']:.1f} V")
    print({k:o[k] for k in o if k.endswith("_Nm")})
