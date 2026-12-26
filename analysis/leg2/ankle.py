"""The ankle's spring, screw lead and motor heat chosen together: whole designs, each through the same list.
python ankle.py            ankle.json and the table
python ankle.py --check    hand sums and the stored file
Crank 46 mm, no spring in line with the screw. Windings after an hour at a steady walk, room 30 C, limit 120 C. Torque at 10 % charge with windings at 100 C. All computed; screws' ratings printed, page beside each."""
import sys,json
import numpy as np
import leg,drive as D,motor as M,heat as H
from leg import HERE
PI=np.pi; W=D.wired(); SK="https://www.skf.com/skf/campaign/mechatronicsin/media/4351_EN.pdf"
RB="SKF precision rolled ball screws, pages 16-17 and 50-51 (the parent leg's list of screws, in the history of this repository; read by the parent, its host refuses today)"
SCREW={
 "ball 10x4":dict(lead=4.,d0=10.,mu=.006,nd=50000,Ca=4500,C0=5500,nut="21 x 28",fits=True,source=RB),
 "planetary 8x4":dict(lead=4.,d0=8.,mu=.007*9.04-.04,nd=160000,Ca=11240,C0=19590,nut="25 x 44",fits=False,source=SK+" pages 38, 39, 84"),
 "recirculating roller 10x2":dict(lead=2.,d0=10.,mu=.010,nd=30000,Ca=8900,C0=11400,nut="22 x 40",fits=False,source=SK+" pages 64, 84"),
 "ball 10x2":dict(lead=2.,d0=10.,mu=.006,nd=70000,Ca=1500,C0=2900,nut="not read",fits=None,source="THK BNK1002-3, read only in a search result: not opened, not to be quoted"),
 "planetary 10x3, wished":dict(lead=3.,d0=10.,mu=.010,nd=160000,Ca=None,C0=None,nut="unknown",fits=None,source="no catalogue opened: what such a screw would give"),
 "planetary 10x2.5, wished":dict(lead=2.5,d0=10.,mu=.010,nd=160000,Ca=None,C0=None,nut="unknown",fits=None,source="no catalogue opened: what such a screw would give"),
 "planetary 10x2, wished":dict(lead=2.,d0=10.,mu=.010,nd=160000,Ca=None,C0=None,nut="unknown",fits=None,source="no catalogue opened: what such a screw would give")}
def curve(at=-6.,n=21,step=24.,slope=3.):
    """the ankle owner's 21 single discs 31.5 x 16.3 x 2, lever 18: 24 Nm at engagement, 72 at 10 up, 100 at 20 up; moved in angle, or with another number of discs (same preload, slope by 21/n)"""
    q=slope*21/n; return dict(parallel_curve=[[at,at+16,at+26],[step,step+16*q,step+26*q*.975]])
SPRING={"none":dict(parallel_curve=None),"A 21 discs from -6":curve(),"A from -3":curve(-3),"A from 0":curve(0.),"A from -2":dict(parallel_curve=D.BASE["ankle"]["parallel_curve"]),"A from +2":curve(2.),"B 15 pairs from -6":dict(parallel_curve=[[-6,10,20],[28,86,117]]),"B from 0":dict(parallel_curve=[[0,16,20],[28,86,99]]),"C 24 thin discs from -6":dict(parallel_curve=[[-6,10,20],[15,43,60]]),"C from 0":dict(parallel_curve=[[0,16,20],[15,43,50]])}
def ga(sc,sp,**kw): s=SCREW[sc]; return dict(rigid=True,lead_mm=s["lead"],pitch_mm=s["d0"],mu=s["mu"],**(sp if isinstance(sp,dict) else SPRING[sp]),**kw)
C=D.cases()
def hour(k,m,g,mins=60): return H.walk(k,m,mins,wiring=W,ga=g,v=.5 if "stair" in k else 1.25,dt=15.,until=H.LIM+80)[0]
def strong(k,g,js=("ankle",)): return D.heaviest(lambda m:D.run(C[k],m,10,100,100,W,ga=g),js)
def coolest(k,g,i=2,lo=30,hi=140):
    ok=lambda m:hour(k,m,g)[i]<H.LIM
    if not ok(lo): return 0
    while hi-lo>2: q=(lo+hi)//2; lo,hi=(q,hi) if ok(q) else (lo,q)
    return lo
def band(k,g,top=None):
    """lightest and heaviest that stay below the limit for an hour (a light person must fight the helper), and minutes from cool to the limit at 60, 80, 100 kg. top: toes held no higher than this (users of a powered leg climb with 15.8 degrees: https://pmc.ncbi.nlm.nih.gov/articles/PMC12447845/)"""
    keep=C[k]
    if top: C[k]=dict(keep,ankle=np.minimum(keep["ankle"],top))
    ok=[m for m in range(30,131,5) if hour(k,m,g)[2]<H.LIM]; t={m:round(H.walk(k,m,60,wiring=W,ga=g,v=.5 if "stair" in k else 1.25,dt=5.,until=H.LIM)[1],1) for m in(60,80,100)}; o=dict(hour_from_to_kg=[min(ok),max(ok)] if ok else None,minutes_to_limit={m:(None if v>=59.9 else v) for m,v in t.items()},strong_kg=strong(k,g)); C[k]=keep; return o
def rpm(k,sc): d=D.demand(C[k],"ankle",80); r=D.reach("ankle",d["deg"],{}); return float(np.abs(d["w"]*r).max()/SCREW[sc]["lead"]*1000*60)
def loads(m,sc,sp,k="level_1.25"):
    """peak and cubic mean force on the screw [N], turns a stride"""
    d=D.demand(C[k],"ankle",m); r=D.reach("ankle",d["deg"],{}); g=ga(sc,sp); F=np.abs(d["tj"]-D.helper(d["deg"],g))/r; v=np.abs(d["w"]*r); return float(F.max()),float((D.mean(F**3*v)/D.mean(v))**(1/3)),float(D.mean(v)*d["T"]/SCREW[sc]["lead"]*1000)
def trip(m,sc,sp):
    """static pull in a trip, a hard one (mean and one spread, 1.73 Nm/kg), helper left out, and the blow of the rotor when the heel meets the floor: joint turned at 0.3 m/s over a 45 mm heel, heel of 100 N/mm (both assumed)"""
    F=1.73*m/float(D.reach("ankle",np.array([0.]),{})[0]); J=D.params("ankle",M.motor(W),60,g=ga(sc,sp))[14]; me=J*(2*PI/SCREW[sc]["lead"]*1000)**2; k=1e5*.045**2/.046**2; return F,float(.3/.045*.046*np.sqrt(k*me)),me
def quick(sc,sp):
    g=ga(sc,sp); t=[hour("level_1.25",m,g) for m in(60,80,100)]; return dict(ankle_C=[round(float(x[2])) for x in t],knee_C=[round(float(x[0])) for x in t],ankle_copper_W=[round(D.mean(D.run(C["level_1.25"],m,60,100,100,W,ga=g)["ankle"]["Pcu"]),1) for m in(60,80,100)],cool_for_an_hour_kg=coolest("level_1.25",g),strong_kg={k:strong(k,g) for k in("level_1.25","stair_up","ramp_up_10")})
def full(sc,sp):
    s=SCREW[sc]; g=ga(sc,sp); o=dict(quick(sc,sp),screw=dict(s,efficiency_pushing=round(D.eta(s["d0"],s["lead"],s["mu"])[0],3),efficiency_pushed=round(D.eta(s["d0"],s["lead"],s["mu"])[1],3))); lim=s["nd"]/s["d0"]
    o["rpm"]={k:round(rpm("level_"+k,sc)) for k in("0.8","1.25","1.6")}; o["rpm_allowed"]=lim; o["speed_ok"]=all(v<=lim for v in o["rpm"].values())
    V=D.pack(10); m=M.motor(W); o["rpm_the_motor_can_do"]={f"{t} Nm":round(next((w for w in range(1500,20,-5) if M.Tmax(m,w,(V["V0"]-12*V["R"])*D.A["mod"],100.,Imax=D.stage()["Ipk"])>=t),0)*30/PI) for t in(.3,.8,1.2)}; o["bus_V_at_10pct_12A"]=round(V["V0"]-12*V["R"],1)
    o["life"]={}
    for q in(60,80,100): F,Fm,n=loads(q,sc,sp); o["life"][q]=dict(peak_N=round(F),cubic_mean_N=round(Fm),turns_a_stride=round(n,1),million_strides=None if not s["Ca"] else round((s["Ca"]/Fm)**3/n,1),years_at_2000_strides_a_day=None if not s["Ca"] else round((s["Ca"]/Fm)**3*1e6/n/2000/365,1))
    o["trip"]={}
    for q in(60,80,100): F,B,me=trip(q,sc,sp); o["trip"][q]=dict(pull_N=round(F),heel_blow_N=round(B),static_safety=None if not s["C0"] else round(s["C0"]/F,2))
    o["rotor_felt_as_kg_on_the_screw"]=round(me,1); a=[D.mean(D.run(C["level_1.25"],80,60,100,100,W,ga=dict(g,**x))["ankle"]["Pcu"]) for x in({},dict(no_inertia=True))]; o["copper_W_80kg_with_and_without_rotor_inertia"]=[round(x,1) for x in a]
    z=D.run(C["level_1.25"],80,60,100,100,W,ga=g)["ankle"]; i=np.arange(101)>=66; o["swing"]=dict(copper_W_mean_in_swing_80kg=round(float(z["Pcu"][i].mean()),1),spring_Nm_most_in_swing=round(float(D.helper(z["deg"][i],g).max()),1),ankle_deg_most_in_swing=round(float(z["deg"][i].max()),1))
    o["all_strong_kg"]={k:strong(k,g) for k in C if k[0]!="_"}; o["hour_kg"]={k:min(coolest(k,g),o["all_strong_kg"][k] or 0) for k in("level_0.8","level_1.25","level_1.6","stair_up","stair_down","ramp_up_10","ramp_down_10")}; return o
PATHS={"as drawn":{},"covers joined to the frame, 2 W/K":{("frame","covers"):(1,2.)},"windings potted to their housings, half the resistance":{("ankle_winding","ankle_housing"):(2,0),("knee_winding","knee_housing"):(2,0)},"both, and housings to the frame doubled":{("frame","covers"):(1,2.),("ankle_winding","ankle_housing"):(2,0),("knee_winding","knee_housing"):(2,0),("ankle_housing","frame"):(2,0),("knee_housing","frame"):(2,0)}}
SOFT=1.2/1.51                         # Open Source Leg wearers pushed off with 1.2 Nm/kg, able-bodied 1.51 (gait.json)
def paths(sc,sp):
    """what a better way out for the heat does; the knee is judged alone, the ankle's runaway would hide it"""
    o={}; g=ga(sc,sp)
    for n,w in PATHS.items():
        H.WHATIF.clear(); H.WHATIF.update(w); k=coolest("level_1.25",g); o[n]=dict(ankle_C={m:round(float(hour("level_1.25",m,g)[2])) for m in(60,80)},cool_for_an_hour_kg=k)
        keep={x:C["level_1.25"][x] for x in C["level_1.25"]}; C["level_1.25"]=dict(keep,mankle=keep["mankle"]*SOFT)
        o[n]["cool_if_pushing_off_with_1_2_Nm_kg"]=coolest("level_1.25",g); C["level_1.25"]=keep
    H.WHATIF.clear(); return o
def known():
    """the 25 W seen from other people's ankles"""
    d=D.demand(C["level_1.25"],"ankle",60); rms=float(np.sqrt(D.mean(d["tj"]**2))); m=M.motor(W); km=m["kT"]/np.sqrt(1.5*m["R"]); N=2*PI*.046/.004; ours=(rms/(N*D.eta(10.96,4.)[0]*km))**2; osl=(rms/(50*.9**2*.265))**2; f=C["level_1.6"]; z=D.run(f,80,60,60,60,W,ga=ga("ball 10x4",curve(0.))); a=z["ankle"]; E=D.mean(a["Pe"])*f["T"]; w=D.mean(a["give"]*a["w"])*f["T"]
    return dict(ankle_rms_Nm_60kg=round(rms,1),ours_by_hand_W_cold=round(ours,1),same_walk_on_Open_Source_Leg_W=round(osl,1),osl="motor constant 0.265 printed; ratio 50 taken from its range, 0.9 a stage: https://pmc.ncbi.nlm.nih.gov/articles/PMC7581510/; no helper spring",vanderbilt="ankle with a 4.2 Nm/deg helper from 1.6 deg up, 85.7 kg, drew 40.7, 69.8, 88.2 W from the battery at slow, normal, fast: measured, whole ankle, https://pmc.ncbi.nlm.nih.gov/articles/PMC4627943/",mit="ankle with helper: 30 J in, 20 J out a step, 80 kg, 1.75 m/s: 10 J lost, https://pmc.ncbi.nlm.nih.gov/articles/PMC3234569/",ours_1_6_m_s_80kg_helper=dict(in_J=round(E,1),out_J=round(w,1),lost_J=round(E-w,1)))
def main():
    o=dict(made_from=leg.fingerprint(),kind="computed; nothing built",wiring=W,crank_mm=46,known=known(),grid={})
    for sc in("ball 10x4","planetary 10x3, wished","planetary 10x2, wished"):
        for sp in SPRING: o["grid"][sc+" | "+sp]=quick(sc,sp)
    G={}                                                            # what spring would the ankle like, if any could be made: step and slope free
    for st in(0,12,24):
        for k in(2,3,4,5,7):
            for a in(-8,-6,-4,-2,0,2): G[f"{st} Nm, {k} Nm/deg, from {a}"]=round(D.mean(D.run(C["level_1.25"],80,60,100,100,W,ga=ga("ball 10x4",dict(parallel_step_Nm=st,parallel_Nm_per_deg=k,parallel_from_deg=a)))["ankle"]["Pcu"]),1)
    o["free_spring_copper_W_80kg_ball_10x4"]=dict(sorted(G.items(),key=lambda x:x[1])[:12]); o["designs"]={}
    for sc,sp in(("ball 10x4","A from -2"),("ball 10x4","A 21 discs from -6"),("ball 10x4","A from 0"),("ball 10x4","B from 0"),("planetary 8x4","A from 0"),("recirculating roller 10x2","A from 0"),("ball 10x2","A from 0"),("planetary 10x2.5, wished","A from 0")): o["designs"][sc+" | "+sp]=full(sc,sp)
    b=ga("ball 10x4","A from -2"); o["proposal"]=dict(screw="ball 10x4",spring="A, 21 discs, engaged from 2 toes-down",activities={k:band(k,b,15.8 if "stair" in k else None) for k in("level_0.8","level_1.25","level_1.6","stair_up","stair_down","ramp_up_10","ramp_down_10")})
    o["heat_paths"]={"ball 10x4 | A from -2":paths("ball 10x4","A from -2"),"planetary 10x2, wished | A from -2":paths("planetary 10x2, wished","A from -2")}
    v=ga("ball 10x4",dict(parallel_Nm_per_deg=4.2,parallel_from_deg=1.6)); o["known"]["our_model_with_vanderbilts_spring_and_wearer"]=[dict(speed=k,ours_W=round(q,1),measured_W=w,miss_pct=round(100*(q/w-1))) for k,w in(("0.8",40.7),("1.25",69.8),("1.6",88.2)) for q in[D.mean(D.run(C["level_"+k],85.7,60,60,60,W,ga=v)["ankle"]["Pe"])]]
    return o
def say(o):
    print("the heat seen from other ankles:",json.dumps(o["known"],indent=1)); print("copper W at 60, 80, 100 kg; windings after an hour at 1.25 m/s; cool up to; strong up to at 10 %")
    for k,q in o["grid"].items(): print(f"  {k:46s}{q['ankle_copper_W']} W {q['ankle_C']} C, {q['cool_for_an_hour_kg']} kg; {q['strong_kg']}")
    print("free spring, best first:",o["free_spring_copper_W_80kg_ball_10x4"])
    print("proposal:",json.dumps(o["proposal"],indent=1)); print("ways out for the heat:",json.dumps(o["heat_paths"],indent=1))
    for k,q in o["designs"].items(): print("\n"+k+"\n ",json.dumps({x:y for x,y in q.items() if x not in("knee_C","strong_kg")}))
def check():
    bad=[]
    def t(ok,x): print("ok  " if ok else "FAIL",x); bad.append(x) if not ok else None
    F=json.load(open(HERE+"/ankle.json")); t(F["made_from"]==leg.fingerprint(),"ankle.json is from the solids as they are now"); a=275*PI/180*.046/.004*60/2/PI*2*PI; b=rpm("level_1.25","ball 10x4"); t(abs(a/b-1)<.06,f"speed at push-off by hand {a:.0f}, script {b:.0f} rpm"); e=D.helper([-20,-6,0,10,15,20],curve()); t(np.abs(e-[0,24,42,72,86,100]).max()<2.5,"spring curve against its owner's sums: "+str(np.round(e,1))); q=quick("ball 10x4","A from 0"); t(abs(q["ankle_C"][1]-F["grid"]["ball 10x4 | A from 0"]["ankle_C"][1])<=1,"one design again, as stored"); return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/ankle.json","w"),indent=1,default=float); say(o)
