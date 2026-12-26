"""What the body asks and what this leg gives, from a full battery to a nearly empty one, motors cold and hot, 60 to 110 kg; which limit binds first; what one change mends, and for whom.
python evening.py            evening.json and the headline (about a minute)
python evening.py --check    the stored file, and the solver against a slow and simple second one
Hot = as warm as an hour at 1.25 m/s leaves this person's motors (heat.py), never above 120 C, where the leg must cut back. Cold = 20 C.
The leg: ankle screw 10x4 with the helper spring, both motors in delta, windings in resin and greased thrust discs (drawn). Room 30 C where not said.
Asked: able-bodied people (analysis/gait, Nuckols 2020), 1.51 Nm/kg at push-off; level_1_25_soft is the same walk at 1.2, as Open Source Leg wearers did (PMC7581510, table 2)."""
import sys,json,functools
import numpy as np
import leg,drive as D,heat as H,motor as M,electric as E
from leg import HERE
ACT=dict(level_1_25=("level_1.25",60),level_1_25_soft=("soft",60),fast_walk_1_6=("level_1.6",15),stairs_up=("stair_up",1.5),stairs_down=("stair_down",1.5),ramp_up_10=("ramp_up_10",5),ramp_up_15=("ramp_up_15",5),ramp_down_10=("ramp_down_10",5),ramp_down_15=("ramp_down_15",5))      # our case, and minutes without a rest that it must last from cool: assumed (stairs: about five floors)
TOE=15.8                                             # deg toes-up on stairs: as far as people on powered legs went, https://pmc.ncbi.nlm.nih.gov/articles/PMC12447845/ ; able-bodied people go further, into the helper spring
CASES=dict(D.cases(),soft=D.soft(D.cases()["level_1.25"]))
for _n in("stair_up","stair_down"): CASES[_n]=dict(CASES[_n],ankle=np.minimum(CASES[_n]["ankle"],TOE))
CHARGE=(100,30,10); MASS=D.MASS
STUMBLE=dict(knee=(2.10,.40),ankle=(1.53,.20),source="King 2019, mean and spread of 7 people, https://doi.org/10.1186/s12984-019-0527-7"); BRAKE=json.load(open(HERE+"/drivejoints.json"))["knee_capacity"]["brake_Nm"]       # Nm at the motor, from the drives' owner's sum
DELTA,STAR="delta-parallel","star-parallel"; B0="as decided"; PATHS="drawn: resin and greased discs"; SHEET="+ sheet, ankle can to calf shell, 0.5 W/K"; ALL="+ ankle to calf shell and knee to front shells, 0.5 W/K each"
STAGE_TOP=None                                       # W/K from one transistor's copper to its cooler; None: as electric.py works it out for the drawn cooler. The one number to change when the boards' owner has a better one
S24=[[-2,9.5,13,20],[20,41,47,57]]                  # Nm, softer helper stack of 24 discs of 1.75 mm: the ankle owner's figures
OPT={B0:dict(),                                      # heat: which paths of heat.py; the rest goes to drive.run
 "without resin and grease":dict(heat="without resin and grease"),
 "heat: ankle can to calf shell, sheet of 0.5 W/K":dict(heat=SHEET),
 "heat: that and the knee's can to the front shells":dict(heat=ALL),
 "crank: knee 58 mm instead of 54 (bends less far)":dict(gk=dict(crank_mm=58.)),
 "spring: the softer helper of 24 discs":dict(ga=dict(parallel_curve=S24)),
 "motors still in delta":dict(wiring=DELTA),
 "spring: 20 discs of 34 mm, offered by the ankle's owner":dict(ga=dict(parallel_curve=[[-2,0,5,9.5,13,16,20],[23,29,42,54,63,70,79]])),
 "motor: a quarter more current at the peak":dict(peak=1.25),
 "cells: twelve instead of ten":dict(cells=12),
 "cells: two strings of ten":dict(strings=2)}
def split(key):
    """an option as (words for drive.run, wiring, heat paths)"""
    q=dict(OPT[key]); return q,q.pop("wiring",STAR),H.drawn_ways()[q.pop("heat",PATHS)]
def warm_walk(key,case,m,minutes,room=30.,extra=None,**kw):
    q,w,way=split(key); q.update(extra or {}); keep=H.ROOM; H.ROOM=room; H.WHATIF.clear(); H.WHATIF.update(way)
    try: return H.walk(case,m,minutes,wiring=w,**q,**kw)[0]
    finally: H.ROOM=keep; H.WHATIF.clear()
STAGE_FREE=dict(Ipk=1e6,P_peak_W=1e9)
@functools.lru_cache(None)
def _hot(key,m): 
    T=warm_walk(key,"level_1.25",m,60,dt=20.,until=H.LIM); T=np.minimum(T,H.LIM); return float(T[0]),float(T[2])
def hot(key,m):
    """windings after the hour, between walks reckoned every 20 kg"""
    a=int(np.clip(m//20*20,40,120)); (p,q),(r,s)=_hot(key,a),_hot(key,a+20); t=min(max((m-a)/20,0),1.5); return min(p+(r-p)*t,H.LIM),min(q+(s-q)*t,H.LIM)
def one(act,m,charge,warm,key="as decided",**kw):
    o,w,_=split(key); Tk,Ta=hot(key,m) if warm is True else (20.,20.) if warm is False else warm; o.update(kw); return D.run(CASES[ACT[act][0]],m,charge,Tk,Ta,w,**o)
def top(act,charge,warm,key="as decided",joints=("knee","ankle"),**kw): return D.heaviest(lambda m:one(act,m,charge,warm,key,**kw),joints)
def limits(act,key="as decided",charge=10):
    """heaviest person each limit alone would let through, both joints, the other limits lifted; the lowest is what binds"""
    stiff=dict(V0=45.,R=1e-3,Vcut=25.,Imax=1e4); st=D.stage(); free={**st,**STAGE_FREE}; mins=ACT[act][1]; o={}
    o["motor torque"]=top(act,charge,True,key,pk=stiff,st=free); o["battery (sag and voltage)"]=top(act,charge,True,key,free_torque=True,st=free); o["stage power and peak current"]=top(act,charge,True,key,free_torque=True,pk=stiff)
    def cool(m):
        T=warm_walk(key,CASES[ACT[act][0]],m,mins,v=.5 if "stairs" in act else 1.25,until=H.LIM,dt=20. if mins>10 else 5.,extra=dict(free_torque=True,pk=stiff,st={**free})); return max(T[0],T[2])<H.LIM
    def amps(m):
        z=one(act,m,charge,True,key,free_torque=True,pk=stiff,st=free); T=np.full(H.NL,60.); return all(junction(z,j,T,mins)<=E.LIMIT for j in("knee","ankle"))
    def big(f,lo=20,hi=180):
        if not f(lo): return 0
        while hi-lo>2: q=(lo+hi)//2; lo,hi=(q,hi) if f(q) else (lo,q)
        return lo
    o["motor heat"]=big(cool); o["stage heat"]=big(amps); b=min((v if v is not None else 0,k) for k,v in o.items()); return dict(heaviest_kg_if_only=o,binds_first=b[1],at_kg=b[0],minutes=mins,stage="its transistors below 140 C after these minutes, frame and inside air at 60 C")
OWN={("stage","frame"):(.1,0),("stage","room"):(1,.4)}      # stages on their own plate in the air: 0.4 W/K, assumed
TAU=23.                                              # s: the board follows its copper this slowly: 4.1 J/K of copper, chip and board (electric.py) over 0.175 W/K to the comb
def board(z,T,own,x=1.,start=None,sec=1e9):
    """share of the motors' peak current each drive board lets through, by its own thermistor; start: what it read before, sec ago"""
    r={j:H.thermistor(j,x*D.mean(z[j]["Pst"]),T,own) for j in("knee","ankle")}
    if start: r={j:r[j]+(start[j]-r[j])*np.exp(-sec/TAU) for j in r}
    return {j:min(1.,H.board_amps(r[j])/M.motor(STAR)["Ipk"]) for j in r}
def tired(m,key=B0,room=30.,own=False):
    """the leg after an hour's walk on the level at 1.25 m/s, 1.51 Nm/kg asked, the controller cutting back on copper and on a warm frame, the drive boards on themselves"""
    q,w,way=split(key); way={**way,**OWN} if own else way; bd=dict(knee=1.,ankle=1.); keep=H.ROOM; H.ROOM=room; H.WHATIF.clear(); H.WHATIF.update(way); c=CASES["level_1.25"]; C=np.array([H.shape()["C"][n] for n in H.NODE]); T=np.full(H.NL,room); f=np.ones(2); dt=15.
    try:
        for k in range(240):
            if k%6==0: A,b=H.matrix(H.ours(T,1.25)); S=np.linalg.inv(np.diag(C/dt)+A)
            f=.8*f+.2*np.array([min(H.fade(T[0]),bd["knee"]),min(H.fade(T[2]),H.fade(T[4],H.FADE_FRAME),bd["ankle"])]); W,z=H.watts(c,m,T,w,60,**dict(q,peak=dict(knee=max(f[0],.02),ankle=max(f[1],.02)))); bd=board(z,T,own); T=S@(C/dt*T+b+W)
        return T
    finally: H.ROOM=keep; H.WHATIF.clear()
def climb(T0,m,charge,minutes,touch=True,w=STAR,x=1.,own=False,room=30.):
    """lumps after climbing so long with the motors' peak current cut on copper as it warms, and on the frame if `touch`; stairs are slow: little wind"""
    keep=H.ROOM; H.ROOM=room; H.ENV["stage_x"]=x; H.WHATIF.clear(); H.WHATIF.update({**split(B0)[2],**(OWN if own else {})}); C=np.array([H.shape()["C"][n] for n in H.NODE]); T=T0.copy(); n=max(3,int(minutes*60/10)); dt=minutes*60/n; f=np.ones(2)
    try:
        for k in range(n):
            if k%6==0: A,b=H.matrix(H.ours(T,.5)); S=np.linalg.inv(np.diag(C/dt)+A)
            f=.6*f+.4*np.array([H.fade(T[0]),min(H.fade(T[2]),H.fade(T[4],H.FADE_FRAME) if touch else 1.)]); W=H.watts(CASES["stair_up"],m,T,w,charge,peak=dict(knee=max(f[0],.02),ankle=max(f[1],.02)))[0]
            T=S@(C/dt*T+b+W)
        return T
    finally: H.ROOM=keep; H.ENV["stage_x"]=1.; H.WHATIF.clear()
def junction(z,j,T,minutes,x=1.,own=False):
    """hottest transistor of a stage after so many minutes of this stride: the boards' owner's model"""
    n=max(1,round(minutes*60/z["T"])); keep=dict(E.P); E.P.update({k:keep[k]*x for k in("rds","rx","shunt","scale","eV","eVA","eA2","dt")})      # x: losses so many times higher, as the boards' owner scales them
    try: return float(E.heat(z[j]["I"],z["T"]/(len(z[j]["I"])-1),float(np.mean(z["V"])),float(T[6] if own else T[4]),float(T[7]),j,n,T0=float(T[6]),extra_top=STAGE_TOP)[0])
    finally: E.P.update(keep)
def worst(z,j):
    g=D.gap(z,j); y=z[j]; i=int(np.argmax(y["ask"])); return dict(peak_asked_Nm=round(float(y["ask"][i]),1),given_there_Nm=round(float(y["give"][i]),1),most_short_Nm=round(float(g["short_Nm"]),1),why=g["why"] if g["short_Nm"]>1 else "met")
def stairs(m,charge,T0,w=STAR,x=1.,own=False):
    """climbing without a stop: what each limit alone leaves of the motors' peak current and of the moment, after a flight (15 s), a minute, ten"""
    lv=D.run(CASES["level_1.25"],m,60,min(T0[0],120.),min(T0[2],120.),w); before={j:min(75.,H.thermistor(j,x*D.mean(lv[j]["Pst"]),T0,own)) if T0[4]>31 else 30. for j in("knee","ankle")}      # the boards when the climb starts: warm from the walk, or rested
    o={}; run=lambda T,p:D.run(CASES["stair_up"],m,charge,min(float(T[0]),H.LIM+5),min(float(T[2]),H.LIM+5),w,peak=p)
    for t in(.25,1.,10.):
        T=climb(T0,m,charge,t,False,w,x,own); Tt=climb(T0,m,charge,t,True,w,x,own); full=run(T0,dict(knee=1.,ankle=1.)); share={}
        share["copper"]=dict(knee=H.fade(T[0]),ankle=H.fade(T[2])); share["touch"]=dict(knee=1.,ankle=H.fade(Tt[4],H.FADE_FRAME)); s={}
        for j in("knee","ankle"):
            f=lambda p:junction(run(T0,{**dict(knee=1.,ankle=1.),j:p}),j,T0,t,x,own); s[j]=1.
            if f(1.)>E.LIMIT:
                lo,hi=0.02,1.
                for _ in range(7): p=(lo+hi)/2; lo,hi=(p,hi) if f(p)<=E.LIMIT else (lo,p)
                s[j]=lo
        share["transistor"]=s; g=dict(knee=1.,ankle=1.)                    # the board: the hotter it reads the less it lets through, the less it heats: found by halving steps
        for _ in range(12): b=board(run(T0,{j:max(g[j],.02) for j in g}),Tt,own,x,before,t*60); g={j:.5*g[j]+.5*b[j] for j in g}
        share["drive board"]=g; r_board={j:round(H.thermistor(j,x*D.mean(full[j]["Pst"]),Tt,own)) for j in s}; e=lambda S:{j:worst(run(T,{k:max(S[k],.02) for k in S}),j) for j in S}
        r=dict(windings_C=[round(float(T[0])),round(float(T[2]))],frame_C=round(float(Tt[4])),transistor_C={j:round(junction(full,j,T0,t,x,own)) for j in s},board_C_if_uncut=r_board,current_left={k:{j:round(v[j],2) for j in v} for k,v in share.items()},nothing_cut=e(dict(knee=1.,ankle=1.)),**{k+" alone":e(v) for k,v in share.items()})
        al={j:min(v[j] for v in share.values()) for j in s}; r["all"]=e(al); r["binds"]={j:(min(share,key=lambda k:share[k][j]) if al[j]<1 else ("battery or motor torque" if r["all"][j]["why"]!="met" else "nothing")) for j in s}
        r["helper_spring_Nm_at_the_ankle_peak"]=round(float(D.helper(np.array([full["ankle"]["deg"][int(np.argmax(full["ankle"]["ask"]))]]),D.BASE["ankle"])[0]),1); o[f"{t:g} min"]=r
    return o
def _upto(KG,P,may):
    keep=H.KG; H.KG=KG
    try: return H.upto(P,may)
    finally: H.KG=keep
def _big(f,lo=40,hi=140):
    if not f(lo): return 0
    while hi-lo>1: q=(lo+hi)//2; lo,hi=(q,hi) if f(q) else (lo,q)
    return lo
def stumble(key="as decided"):
    """the worst instant of a trip: the knee is pushed closed while it must hold"""
    d=json.load(open(leg.ROOT+"/analysis/gait/gait.json"))["cases"]["stumble"]; i=int(np.argmax(d["knee_Nm_per_kg"])); a=float(d["knee_deg"][i]); k=int(np.argmax(d["ankle_Nm_per_kg"])); b=float(np.clip(d["ankle_deg"][k],-20,20)); q,w,_=split(key); w=w if isinstance(w,dict) else dict(knee=w,ankle=w); o={}
    for warm,T in(("cold",20.),("hot",H.LIM)):
        for j,ang,g in(("knee",a,q.get("gk")),("ankle",b,q.get("ga"))):
            g=D.laid(j,g); m=M.motor(w[j],q.get("peak",1.)); s=D.params(j,m,T,g=g); r=float(D.reach(j,np.array([ang]),g)[0]); Tm=M.T_of_i(m,min(m["Ipk"],D.stage()["Ipk"]))*(1-M.MAG*(T-20)); hold=lambda t:(t+s[11])/(s[0]/2/np.pi*s[9]-s[12])*r; extra=float(D.helper(ang,g)) if j=="ankle" else 0.; mu,sd=STUMBLE[j]
            o[f"{j}_{warm}"]=dict(angle_deg=round(ang,1),holds_Nm=round(hold(Tm)+extra,1),asks_Nm_per_kg=mu,carries_kg_in_mean_trip=int((hold(Tm)+extra)/mu),**({"with_brake_Nm":round(hold(Tm+BRAKE),1),"with_brake_carries_kg":int(hold(Tm+BRAKE)/mu),"with_brake_carries_kg_hard_trip":int(hold(Tm+BRAKE)/(mu+sd))} if j=="knee" else {}))
    return o
def main():
    B="as decided"; o=dict(made_from=leg.fingerprint(),stage=D.stage()["from_"],wiring_in_the_solids=D.wired(),wiring_used=STAR,units="Nm at the joint",hot_windings_C={m:[round(x) for x in hot(B,m)] for m in MASS}); G={}; T={}
    for act in ACT:
        G[act]={}; T[act]={}
        for ch in CHARGE:
            for warm in(False,True):
                n=f"{ch} %, {'hot' if warm else 'cold'}"; T[act][n]=dict(both=top(act,ch,warm),knee=top(act,ch,warm,joints=("knee",)),ankle=top(act,ch,warm,joints=("ankle",))); G[act][n]={}
                for m in MASS: z=one(act,m,ch,warm); G[act][n][m]={j:{k:(round(v,1) if isinstance(v,float) else v) for k,v in D.gap(z,j).items()} for j in("knee","ankle")}; G[act][n][m]["V_min"]=round(float(z["V"].min()),1)
    o["asked_and_given"]=G; o["heaviest_kg"]=T; o["limits_10pct_hot"]={a:limits(a) for a in ACT}; o["stumble"]=dict(stumble(),source=STUMBLE["source"],brake=f"{BRAKE} Nm at the motor, drivejoints.json")
    z=one("stairs_up",100,10,(72.,105.)); o["the_old_question_in_delta"]=D.gap(one("stairs_up",100,10,(72.,105.),"motors still in delta"),"knee"); o["the_old_question"]=dict(what="100 kg, stairs up, 10 % charge, windings 72 and 105 C, star",old_leg_gave_Nm=99,old_leg_was_asked_Nm=121,**{k:v for k,v in D.gap(z,"knee").items()},ankle=D.gap(z,"ankle"))
    o["evening_stairs"]={}
    for m in(80,100):
        T=tired(m); cold=np.full(H.NL,30.); o["evening_stairs"][m]=dict(after_the_hour_C={n:round(float(x)) for n,x in zip(H.NODE,T)},**{f"{ch} % after the hour":stairs(m,ch,T) for ch in(30,10)},**{"10 % after the hour, stage losses x 1.45":stairs(m,10,T,x=1.45),"10 % after the hour, motors in delta":stairs(m,10,tired(m,"motors still in delta"),DELTA),"10 % after the hour, stages on their own plate":stairs(m,10,tired(m,own=True),own=True)},**{"30 % after a night's rest":stairs(m,30,cold)})
    C={}; soft=CASES["soft"]
    for k in OPT:
        c=dict(stairs_30=top("stairs_up",30,True,k),knee_on_stairs_30=top("stairs_up",30,True,k,joints=("knee",)),stairs_10=top("stairs_up",10,True,k),knee_on_stairs_10=top("stairs_up",10,True,k,joints=("knee",)),level_10=top("level_1_25",10,True,k),level_soft_10=top("level_1_25_soft",10,True,k),fast_10=top("fast_walk_1_6",10,True,k),ramp_up_10=top("ramp_up_10",10,True,k))
        KG=(45,65,85,110); q=lambda case,room,lim:(lambda P:_upto(KG,P,lim))([warm_walk(k,case,m,60,room,dt=30.) for m in KG])
        for p,case in((D.PUSH[0],"level_1.25"),(D.PUSH[1],soft)): c[f"hour_copper_30C_{p}"]=q(case,30.,H.COPPER); c[f"hour_touch_20C_{p}"]=q(case,20.,H.MAY)
        c["strong_enough_kg"]=min(c[x] or 0 for x in("stairs_30","level_10","ramp_up_10")); C[k]=c
    o["changes"]=C; return o
def say(o):
    q=o["the_old_question"]; print(f"the old question, 100 kg on evening stairs: knee gives {q['gives_Nm']:.0f} of the {q['asks_Nm']:.0f} Nm asked ({q['why']}); the old leg 99 of 121. The ankle gives {q['ankle']['gives_Nm']:.0f} of {q['ankle']['asks_Nm']:.0f} ({q['ankle']['why']})")
    for m,z in o["evening_stairs"].items():
        print(f"{m} kg up the stairs; after an hour's walk the frame is at {z['after_the_hour_C']['frame']} C, windings {z['after_the_hour_C']['knee_winding']}/{z['after_the_hour_C']['ankle_winding']}")
        for n,s in z.items():
            if n=="after_the_hour_C": continue
            for t,r in s.items(): k,a=r["all"]["knee"],r["all"]["ankle"]; print(f"  {n}, {t}: knee {k['given_there_Nm']} of {k['peak_asked_Nm']} Nm (most short {k['most_short_Nm']}), stopped by {r['binds']['knee']}; ankle {a['given_there_Nm']} of {a['peak_asked_Nm']}, helper {r['helper_spring_Nm_at_the_ankle_peak']}, stopped by {r['binds']['ankle']}; transistors {r['transistor_C']['knee']}/{r['transistor_C']['ankle']} C, current left "+", ".join(f"{q} {v['knee']}/{v['ankle']}" for q,v in r["current_left"].items()))
    print("heaviest person fully met, kg (knee alone / ankle alone):"); 
    for a,t in o["heaviest_kg"].items(): print(f"  {a:14s}"+"  ".join(f"{n}: {v['both']} ({v['knee']}/{v['ankle']})" for n,v in t.items()))
    print("which limit binds first at 10 %, hot:"); [print(f"  {a:14s}{l['binds_first']} at {l['at_kg']} kg; "+", ".join(f"{k} {v}" for k,v in l["heaviest_kg_if_only"].items())) for a,l in o["limits_10pct_hot"].items()]
    s=o["stumble"]; print(f"stumble: knee holds {s['knee_cold']['holds_Nm']:.0f} Nm cold, {s['knee_hot']['holds_Nm']:.0f} hot at {s['knee_hot']['angle_deg']} deg: a mean trip up to {s['knee_hot']['carries_kg_in_mean_trip']} kg, with the brake {s['knee_hot']['with_brake_carries_kg']}; ankle hot up to {s['ankle_hot']['carries_kg_in_mean_trip']} kg")
    print("one change at a time. strong = the least of stairs at 30 %, level (1.51) and 10 % ramp at 10 %, windings hot; hour = kg at 1.51 / 1.2 Nm/kg; 0 = not even 40 kg"); [print(f"  strong {c['strong_enough_kg']:4d}, hour by copper at 30 C {c['hour_copper_30C_1.51']}/{c['hour_copper_30C_1.2']}, with touch at 20 C {c['hour_touch_20C_1.51']}/{c['hour_touch_20C_1.2']}  {k}: stairs {c['stairs_30']} (knee alone {c['knee_on_stairs_30']}), level {c['level_10']}/{c['level_soft_10']}, fast {c['fast_10']}, ramp {c['ramp_up_10']}") for k,c in o["changes"].items()]
def slow(a,s,i,o,B):
    """the largest share again, the plain way: 400 steps down, bus voltage by halving"""
    Vf=max(B["Vcut"],B["V0"]-B["Imax"]*B["R"])
    for q in np.linspace(1,0,401):
        lo,hi=Vf,B["V0"]+3
        for _ in range(40):
            V=(lo+hi)/2; P=D.power(a,s,i,q,V)[0]; I=(B["V0"]-V)/B["R"]
            if P+o>V*I: hi=V          # too little current flows at this voltage: the bus sinks
            else: lo=V
        V=lo; P=D.power(a,s,i,q,V)[0]
        if P<np.inf and P+o<=V*(B["V0"]-V)/B["R"]+.5: return q
    return 0.
def check():
    bad=[]
    def t(ok,x): print("ok  " if ok else "FAIL",x); bad.append(x) if not ok else None
    F=json.load(open(HERE+"/evening.json")); t(F["made_from"]==leg.fingerprint(),"evening.json is from the solids as they are now"); q=F["the_old_question"]; z=one("stairs_up",100,10,(72.,105.)); t(abs(D.gap(z,"knee")["gives_Nm"]-q["gives_Nm"])<.3,f"evening stairs, 100 kg: {q['gives_Nm']:.1f} Nm as stored")
    B=D.pack(10); d=D.demand(D.cases()["stair_up"],"knee",100); r=D.rows("knee",d); s=D.params("knee",M.motor(STAR),72.); g=[]
    for i in range(0,101,4): Vf=max(B["Vcut"],B["V0"]-B["Imax"]*B["R"]); a=D.give(r,s,i,15.,B["V0"],B["R"],Vf,Vf*(B["V0"]-Vf)/B["R"])[0]; b=slow(r,s,i,15.,B); g.append(abs(a-b)*abs(r[0,i]))
    t(max(g)<2.5,f"fast solver against the slow one, stairs at 10 %: at most {max(g):.2f} Nm apart"); return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/evening.json","w"),indent=1,default=float); say(o)
