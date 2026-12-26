"""python analysis/leg2/knee_fall.py     how hard does the bent knee meet the floor, what does that do to its ball bearings, how thick a pad helps, and how is a fall told from kneeling? Writes knee_fall.json; states.py reads it. Computed; no leg was dropped.
Two ways, side by side. donors: published drops of 75 kg on donors' knees with skin, flesh and kneecap. own: two weights in a row over a hard floor. The lower one is what is hard above the knee's bearings (knee head, socket); it lands through bearings, frame and brow. The upper one is the wearer, who follows through the flesh of his stump."""
import json,os; import numpy as np; from numba import njit; from math import sqrt
H=os.path.dirname(os.path.abspath(__file__)); G=9.81; L="https://pmc.ncbi.nlm.nih.gov/articles/"
C0,B,OUT=3650.,39.5,25.; share=.5*(1+OUT/B); dent=C0/share                      # N one bearing stands without dents (SKF, making/knee_bearing.py); half the distance between the bearings; how far outside the middle the floor pushes (assumed)
F,SD,F_PAD,V0=5932.,2472.,4210.,sqrt(2*G*.025)                                  # donors: 10 to 40 mm of drop, force in a line with speed; 25 mm is the middle: ours
donor=lambda v,kg,f=F: f*v/V0*sqrt(kg/75); at=lambda kg,f=F: round(dent/(f*sqrt(kg/75))*V0,2)      # with the weight by the square root, like a blow on a spring: assumed
HARD=2.2                                                                        # kg above the bearings: hand sum, volumes of the group thigh times density: knee 0.79, socket 1.42
KS=dict(soft=3e6,middle=10e6,stiff=20e6)                                        # N/m from the socket to a hard floor: assumed. The brow's carbon is softer than the metal under it
SINK=dict(soft=.023,middle=.016,stiff=.009)                                     # m the thigh bone moves down the socket in walking: 16 mm, scatter 7 (PMC8383143); that 800 N does this is assumed
CASES={"middle":("middle","middle",1),"middle, flesh as a straight spring":("middle","middle",0),"stiff leg, stiff flesh":("stiff","stiff",1),"soft leg, soft flesh":("soft","soft",0)}      # 1: flesh stiffens as exp(way/sink): assumed
ASK=.40; LEN=.45                                                                # m/s; m from the toes to the knee
@njit
def run(v,m2,ks,sink,hard,t,k,m1):
    x1=x2=0.; v1=v2=v; dt=2e-6; n=60000; O=np.zeros((n,2)); c1=.1*sqrt(ks*m1); c2=.1*sqrt(800/sink*m2); pmax=0.
    for i in range(n):
        f=0.
        if x1>0:
            if t>0:                                                             # pad and leg in a row: straight up to half its thickness, then twenty times as stiff
                e=.5*t; f=x1/(1/k+1/ks)
                if f>k*e: f=k*e+(x1-e-k*e/ks)/(1/(20*k)+1/ks)
                p=x1-f/ks; pmax=max(pmax,p)
            else: f=ks*x1
            f=max(f+c1*v1*(0.3 if t>0 else 1.),0.)
        s=x2-x1; g=0.
        if s>0: g=max((800*(np.exp(s/sink)-1)/1.71828 if hard else 800*s/sink)+c2*(v2-v1),0.)
        v1+=(G+(g-f)/m1)*dt; v2+=(G-g/m2)*dt; x1+=v1*dt; x2+=v2*dt; O[i,0]=f; O[i,1]=g
        if v2<-.05: return O[:i],pmax
    return O,pmax
def fall(v,kg,case,t=0.,k=0.):
    a,b,c=CASES[case]; O,p=run(v,kg-HARD,KS[a],SINK[b],c,t,k,HARD); f=O[:,0]; n=2500 if not t else 0; w=1000; s=np.convolve(f,np.ones(w)/w,"same")[n:]; j=int(s.argmax()); top=f[:n].max() if n else 0.; body=float(s.max()) if not t else float(f.max())
    return dict(first_blow_N=int(round(top,-1)),first_blow_lasts_ms=round(1000*3.14*sqrt(HARD/KS[a]),1) if not t else None,body_follows_N=int(round(body,-1)),body_peak_after_ms=round((j+n)*.002),above_half_for_ms=round(float((s>.5*s.max()).sum())*.002),worse_bearing_N=int(round(max(top,body)*share,-1)),pad_pressed_mm=round(p*1000,1) if t else None)
def clean(o): return {k:v for k,v in o.items() if v is not None}
def dents_at(kg,case):
    a,b=.05,2.
    for _ in range(12):
        c=(a+b)/2
        if fall(c,kg,case)["worse_bearing_N"]>C0: b=c
        else: a=c
    return round((a+b)/2,2)
def thinnest(v,kg,case,limit=C0):
    """thinnest pad, with the stiffness that suits it best, that keeps the worse bearing under the limit"""
    for t in np.arange(2,61,1.)*1e-3:
        best=min(((fall(v,kg,case,t,k)["worse_bearing_N"],k) for k in np.geomspace(5e4,4e6,24)))
        if best[0]<=limit: return dict(mm=round(t*1000),stiffness_N_per_mm=round(best[1]/1000),worse_bearing_N=best[0])
    return dict(mm="more than 60")
if __name__=="__main__":
    own={f"{v} m/s, {kg} kg":{c:clean(fall(v,kg,c)) for c in CASES} for v,kg in((.5,100),(.8,100),(.5,75),(.8,75))}
    o=dict(about=__doc__.split("     ")[1],source=L+"PMC6637232/",source_says="75 kg on donors' knees bent 100 degrees, no pad 5932 N (scatter 2472), knee pad 4210 N, highest 11600 N; force in a line with the speed; falls in real life meet the floor with up to 0.8 m/s",source_flesh=L+"PMC8383143/",
     one_bearing_bears_N=C0,share_of_the_blow_on_the_worse_bearing=round(share,2),blow_that_dents_N=round(dent),stiffness_taken=dict(donors="none put in: what their flesh and kneecap gave, 75 kg",leg_N_per_mm={k:v/1000 for k,v in KS.items()},stump_mm_under_800_N={k:v*1000 for k,v in SINK.items()},hard_weight_above_the_bearings_kg=HARD),
     dents_from_m_s={"75 kg, middle knee":at(75),"75 kg, stiff knee (one scatter up)":at(75,F+SD),"75 kg, soft knee (one scatter down)":at(75,F-SD),"75 kg, knee pad":at(75,F_PAD),"60 kg":at(60),"100 kg":at(100),"100 kg, stiff knee":at(100,F+SD)},
     donors_at_100_kg_N={f"{v} m/s":dict(middle=round(donor(v,100),-1),scatter=[round(donor(v,100,F-SD),-1),round(donor(v,100,F+SD),-1)],worse_bearing=round(donor(v,100)*share,-1)) for v in(.5,.8)},
     own_leg=own,own_leg_dents_from_m_s={f"{kg} kg":{c:dents_at(kg,c) for c in CASES} for kg in(75,100)},
     pad_for_0_8_m_s_100_kg={c:thinnest(.8,100,c) for c in("middle","stiff leg, stiff flesh")},pad_model="straight spring up to half its thickness, then twenty times as stiff; no loss counted, a foam that eats the blow may be thinner",
     asks_from_m_s=ASK,turning_deg_s_at_that_speed=round(ASK/LEN*57.3),jolt_of_the_shank_g=round(ASK*sqrt(KS["middle"]/3.)/G),shank_kg_assumed=3,lowered_knee_m_s="0.1 to 0.3, assumed",lowered_knee_deg_s=[round(v/LEN*57.3) for v in(.1,.3)])
    json.dump(o,open(H+"/knee_fall.json","w"),indent=1); print(json.dumps({k:v for k,v in o.items() if k not in("about",)},indent=1))
