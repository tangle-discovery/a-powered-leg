"""Less heat made at the ankle: where in the stride the motor's watts go, and which helper spring and which foot angle in swing make fewest.
python lessheat.py            lessheat.json and the headline (about a minute)
python lessheat.py --check    the stored file; the watts by phase add up to the whole
80 kg, both motors in star, windings 90 C, 60 % charge, level 1.25 m/s at 1.51 and 1.2 Nm/kg, and stairs up (toes 15.8 at most). Heat = copper, rubbing and power stage of the ankle; the spring's own rub is left out. Computed, nothing built."""
import sys,json,itertools
import numpy as np
import leg,drive as D,evening as V
from leg import HERE
M_,T_,CH=80,90.,60; C=V.CASES; WALK={"1.51":C["level_1.25"],"1.2":C["soft"]}; TOE_MM=185.
PH=dict(early_stance=(0,12),middle_stance=(12,40),push_off=(40,62),swing=(62,100)); IMAX=73.4/np.sqrt(3)                                        # A in a line in star at the motor's printed peak moment
def swung(c,top):
    """the same walk with the ankle never above `top` degrees in swing, joined over 5 % of the stride at both ends"""
    if top is None: return c
    q=np.arange(101.); w=np.clip((q-62)/5,0,1)*np.clip((100-q)/5,0,1); a=np.asarray(c["ankle"],float); return dict(c,ankle=a-w*np.maximum(a-top,0))
def watts(c,g,ch=CH):
    z=D.run(c,M_,ch,T_,T_,V.STAR,ga=g); a=z["ankle"]; p=a["Pcu"]+a["Prub"]+a["Pst"]; i=int(np.argmax(a["ask"])); return dict(heat=D.mean(p),copper=D.mean(a["Pcu"]),peak_A=float(np.abs(a["I"]).max()),short=float(D.gap(z,"ankle")["short_Nm"]),p=p,knee=D.mean(z["knee"]["Pcu"]+z["knee"]["Prub"]+z["knee"]["Pst"]),I=a["I"],pcu=a["Pcu"])
def phases(r):
    o={}
    for n,(a,b) in PH.items(): o[n]=dict(all_W=round(float(np.trapezoid(r["p"][a:b+1])/100),1),copper_W=round(float(np.trapezoid(r["pcu"][a:b+1])/100),1))
    return o
# what the ankle's owner can make of the same discs: start deg, first load kN, Nm at +5 +9.5 +13 +16 +20, his life in years (untested, assumed day)
DRAWABLE=[(-2,1.28,23,(42,54,62,69,78),3.2),(-2,.87,15,(35,47,56,63,72),8),(-2,.44,7,(28,41,51,58,68),8),(0,.44,7,(23,36,45,53,63),20),(0,1.28,23,(37,49,57,65,73),11),(2,.44,7,(17,30,40,48,58),58),(2,1.28,23,(32,44,54,61,71),25),(4,.87,15,(18,32,41,49,59),100),(4,2.1,38,(40,52,61,68,77),23),(6,1.28,23,(None,33,43,51,60),100),(6,2.1,38,(None,47,56,63,72),100)]
def drawable():
    o=[]
    for a,kN,p,y,life in DRAWABLE:
        q=[(a,p)]+[(x,v) for x,v in zip((5,9.5,13,16,20),y) if v is not None and x>a]; g=dict(parallel_curve=[[v[0] for v in q],[v[1] for v in q]]); r={n:watts(c,g) for n,c in WALK.items()}; s=watts(C["stair_up"],g)
        o.append(dict(start_deg=a,first_load_kN=kN,Nm_at_start=p,life_years=life,heat_W={n:round(x["heat"],1) for n,x in r.items()},stairs_W=round(s["heat"],1),stairs_swing_W=phases(s)["swing"]["all_W"],peak_A={**{n:round(x["peak_A"],1) for n,x in r.items()},"stairs":round(s["peak_A"],1)},short_Nm={**{n:round(x["short"],1) for n,x in r.items()},"stairs":round(s["short"],1)}))
    return o
def knee():
    """the knee's watts by kind and phase: no spring helps there"""
    o={}
    for n,c in dict(WALK,stairs=C["stair_up"]).items(): z=D.run(c,M_,CH,T_,T_,V.STAR)["knee"]; f=lambda y:{k:round(float(np.trapezoid(y[a:b+1])/100),1) for k,(a,b) in PH.items()}; o[n]=dict(copper=f(z["Pcu"]),rubbing=f(z["Prub"]),stage=f(z["Pst"]),mean_speed_rpm=round(float(np.abs(z["wm"]).mean()*30/np.pi)))
    return o
def main():
    o=dict(kg=M_,today={},grid={}); base={}
    for n,c in dict(WALK,stairs=C["stair_up"]).items():
        r=watts(c,{}); free=watts(c,dict(parallel_step_Nm=0.,parallel_Nm_per_deg=0.)); base[n]=r; o["today"][n]=dict(ankle_heat_W=round(r["heat"],1),copper_W=round(r["copper"],1),peak_A=round(r["peak_A"],1),by_phase=phases(r),knee_heat_W=round(r["knee"],1),without_any_helper_W=round(free["heat"],1),without_helper_by_phase=phases(free))
    k0=float(np.ptp(D.helper(np.array([-2.,20.]),D.BASE["ankle"])))/22; G=dict(engages_deg=(-2.,0.,2.,4.,6.),preload_Nm=(0.,6.,12.,18.,24.),stiffness_x=(.5,.75,1.,1.25,1.5),swing_top_deg=(None,2.,0.,-2.)); S=[]; st={}
    for a,p,k in itertools.product(*list(G.values())[:3]):
        g=dict(parallel_from_deg=a,parallel_step_Nm=p,parallel_Nm_per_deg=k0*k); st[a,p,k]=watts(C["stair_up"],g)
        for s in G["swing_top_deg"]:
            r={n:watts(swung(c,s),g) for n,c in WALK.items()}; ok=all(r[n]["short"]<=max(1.,base[n]["short"]+.5) for n in r) and st[a,p,k]["short"]<=base["stairs"]["short"]+1. and max(x["peak_A"] for x in(*r.values(),st[a,p,k]))<=IMAX+.5
            S.append(dict(engages_deg=a,preload_Nm=p,stiffness_x=k,swing_top_deg=s,heat_W={n:round(x["heat"],1) for n,x in r.items()},stairs_W=round(st[a,p,k]["heat"],1),peak_A={**{n:round(x["peak_A"],1) for n,x in r.items()},"stairs":round(st[a,p,k]["peak_A"],1)},stairs_short_Nm=round(st[a,p,k]["short"],1),ok=bool(ok),torque_Nm={str(d):round(float(D.helper(np.array([d]),g)[0])) for d in(0,9.5,13.,20.)}))
    sw=np.asarray(WALK["1.51"]["ankle"]); o["swing_angle_measured_deg"]=[round(float(sw[62:].min()),1),round(float(sw[72:98].max()),1)]; top=float(sw[72:98].max()); 
    for x in S: x["toe_lower_mm"]=0 if x["swing_top_deg"] is None else round(max(0.,TOE_MM*np.sin(np.radians(top-x["swing_top_deg"]))))
    pick=lambda key,f:sorted((x for x in S if x["ok"] and f(x)),key=key)[:3]; tot=lambda x:x["heat_W"]["1.51"]+x["heat_W"]["1.2"]
    o["grid"]={k:list(v) for k,v in G.items()}; o["tried"]=len(S); o["passed"]=sum(x["ok"] for x in S); o["best_any_swing_angle"]=pick(tot,lambda x:True); o["best_foot_as_measured"]=pick(tot,lambda x:x["swing_top_deg"] is None); o["best_at_1.2_only"]=pick(lambda x:x["heat_W"]["1.2"],lambda x:True)
    o["todays_spring_other_swing"]={str(s):{n:round(watts(swung(c,s),{})["heat"],1) for n,c in WALK.items()} for s in G["swing_top_deg"]}; o["drawable"]=drawable(); o["knee"]=knee(); o["limits"]=dict(peak_A_in_star=round(float(IMAX),1),rule="moment at least as well met as today, peak current within the motor's printed peak"); return o
def check():
    F=json.load(open(HERE+"/lessheat.json")); bad=[]
    r=watts(WALK["1.51"],{}); f=phases(r)
    for ok,x in((abs(F["today"]["1.51"]["ankle_heat_W"]-r["heat"])<.15,f"today's ankle {r['heat']:.1f} W as stored"),(abs(sum(v["all_W"] for v in f.values())-r["heat"])<.3,"the phases add up")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
def show(x): return f"engages {x['engages_deg']:+.0f}, preload {x['preload_Nm']:.0f} Nm, stiffness x{x['stiffness_x']}, swing "+("as measured" if x["swing_top_deg"] is None else f"at most {x['swing_top_deg']:+.0f} (toe {x['toe_lower_mm']} mm lower)")+f": {x['heat_W']['1.51']}/{x['heat_W']['1.2']} W level, stairs {x['stairs_W']}, peak A {x['peak_A']}, spring at 0/9.5/13/20 {list(x['torque_Nm'].values())}"
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/lessheat.json","w"),indent=1,default=float)
    for n,t in o["today"].items(): print(n,"today",t["ankle_heat_W"],"W, knee",t["knee_heat_W"],t["by_phase"],"| no helper",t["without_any_helper_W"],t["without_helper_by_phase"])
    print("swing angle measured",o["swing_angle_measured_deg"],"; today's spring, other swing:",o["todays_spring_other_swing"],";",o["passed"],"of",o["tried"],"pass")
    print("what the ankle's owner can draw:"); [print("  ",x) for x in o["drawable"]]; print("knee:",o["knee"])
    for k in("best_any_swing_angle","best_foot_as_measured","best_at_1.2_only"): print(k); [print("  ",show(x)) for x in o[k]]
