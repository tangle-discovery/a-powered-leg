"""No cooling air (gaiter off or torn, filter full, inlet under a trouser fold): when do the main board's own sensors under the two drives notice, and when do the boards stop push?
python analysis/leg2/noair.py -> noair.json.  Computed, nothing built. One lump: plate and boards, warmed by the two stages' losses, cooled by the air.
The main board knows the current it orders, so it knows the loss to LOSS_SURE of itself (assumed; to be learned on the leg's first walk with good air) and carries along what the sensors should read with good air and with a dead duct.
It warns when even a leg with 'loss_sure' more loss and good air could not be so warm. Start: after standing with the fans on, plate at the inlet's air."""
import json,sys; from pathlib import Path
import numpy as np
H_=Path(__file__).resolve().parent; sys.path.insert(0,str(H_))
import drive as D,heat as H,onelayout as O
LOSS_SURE=.15; READ_K=.5; ROOM=30.; WARM_IN=5.; LOSS=1.45           # assumed: loss known to 15 %, sensors against each other half a kelvin; inlet 5 K over the room under trousers, stage losses 1.45 times the sheets', both as in the sums' own scripts
GOOD=.60                                                            # W/K at 1.0 l/s, onelayout.json; what the ribs give with less air is there too
DEAD=.05                                                            # W/K without air, assumed by open_back.py
def lump(): return float(H.shape()["C"]["stage"])
def rise(P,G,C,t): return P/G*(1-np.exp(-np.asarray(t,float)*G/C))
def one(case,kg,G,C,e=LOSS_SURE):
    s=H.stage_now(D.cases()[case],kg); P=LOSS*sum(w for w,_ in s.values()); t=np.arange(1,4*3600.); r=rise(P,G,C,t)
    see=r-READ_K>(1+e)/(1-e)*rise(P,GOOD,C,t)+READ_K                 # the worst: this leg loses less than it thinks
    top=ROOM+WARM_IN+r; k=H.FIELD["board_K_W"]; over=np.zeros(len(t),bool)
    for w,I in s.values(): over|=top+k*w*LOSS>=H.board_C_for(I)
    f=lambda b:int(t[np.argmax(b)]) if b.any() else None
    return dict(W=round(P,1),warns_after_s=f(see),push_limited_after_s=f(over),lug_rise_at_warning_K=round(float(r[np.argmax(see)]),1) if see.any() else None)
# ---- the quicker sign: suction at the main board, which lies between the plate's ribs and the fans
ST=dict(part="LPS22HB, one that could serve",noise_Pa_rms=.75,size_mm=[2.,2.,.76],current_uA_at_1_Hz=12,link="https://www.st.com/resource/en/datasheet/lps22hb.pdf")
GRID=np.array([.02,.1,.2,.35,.5,.7,.9,1.1,1.3,1.6,2.])/1e3; TAB={}
def way(Q):
    if not TAB:
        R=[O.way(q) for q in GRID]; TAB.update({n:np.array([r[0][n] for r in R]) for n in R[0][0]}); TAB["W_K"]=np.array([r[1]["W_K"] for r in R])
    return {n:float(np.interp(Q,GRID,v)) if Q<=GRID[-1] or n=="W_K" else float(v[-1]*(Q/GRID[-1])**1.9) for n,v in TAB.items()}
def air(leak_cm2=0.,dirt=1.,inlet=1.,k=.85,speed=1.,exits=1.):
    """l/s through the ribs, Pa under the room at the main board, W/K at the ribs, with the fans at full speed. leak: hole in the gaiter or beside its rim, behind the main board; dirt: times the clean filter's loss; inlet, exits: share of them left open; k: fans between unlucky .7 and printed 1"""
    def up(Q): w=way(Q); return w["filter_assumed"]*dirt+w["inlet_4cm2"]/inlet**2+w["ribs"]
    def through(P):                                                                      # what comes past the ribs under a suction P
        a,b=0.,5e-3
        for _ in range(45): m=(a+b)/2; a,b=(m,b) if up(max(m,1e-6))<P else (a,m)
        return a
    lo,hi=0.,250.
    for _ in range(45):
        P=(lo+hi)/2; q=through(P); Q=q+leak_cm2*1e-4*np.sqrt(P/(2.*.5*O.RHO)); w=way(Q); rest=sum(v/(exits**2 if n=="exits" else 1.) for n,v in w.items() if n not in("filter_assumed","inlet_4cm2","ribs","W_K"))
        lo,hi=(P,hi) if k*192.*speed**2*(1-Q/2/6e-3/speed)-rest>P else (lo,P)
    return dict(l_s=round(q*1e3,2),suction_Pa=round(P,1),W_K=round(way(q)["W_K"],2))
FAULT={"as it should be":{},"gaiter left off, 38 cm2":dict(leak_cm2=38.),"rim not seated or a tear, 5 cm2":dict(leak_cm2=5.),"a tear of 2 cm2":dict(leak_cm2=2.),"a tear of 1 cm2":dict(leak_cm2=1.),"filter at 4 times its clean loss":dict(dirt=4.),"filter at 8 times":dict(dirt=8.),"inlet half covered":dict(inlet=.5),"inlet covered to a fifth":dict(inlet=.2),"high boot, exits closed to a fifth":dict(exits=.2),"high boot, exits closed to a twentieth":dict(exits=.05)}
# ---- how far may an absolute sensor be fooled? fans full, off, full, one second each: middle second against the mean of the two others, worst moment to begin
def fooled(rise_m_s,swing_m,v_peak,stride_s,open_=1.):
    """Pa. rise: the wearer climbs; swing: the board goes up and down once a stride (peak to peak, a hump in the swing's 40 %); v_peak: the board's speed through the air in the swing, its head times open_ (0 closed shell, 1 straight into the opening)"""
    t=np.linspace(0,3+stride_s,8000); f=(t/stride_s)%1; hump=np.where(f<.4,np.sin(np.pi*f/.4)**2,0.); g=O.RHO*9.81
    e=[]
    for p in(-g*(rise_m_s*t+swing_m*hump),.5*O.RHO*(v_peak*hump)**2*open_):
        w=[]
        for t0 in np.linspace(0,stride_s,60): m=[p[(t>=t0+k)&(t<t0+k+1)].mean() for k in range(3)]; w.append(abs(m[1]-(m[0]+m[2])/2))
        e.append(max(w))
    return dict(height=round(float(e[0]),1),wind=round(float(e[1]),1),sum=round(float(sum(e)),1))
GAIT={"level, 1.25 m/s":(0.,.12,3.,1.1),"level, fast, 1.6 m/s":(0.,.14,3.8,.98),"stairs up, 100 steps a minute":(.29,.34,1.8,1.2),"stairs down, 110 steps a minute":(-.31,.34,2.,1.09)}   # assumed, by hand, from general knowledge of walking; stairs with 0.17 m steps, this leg takes two of them a stride
# ---- the gaiter comes off in the middle of a stair: how much lift is left, second by second, when the drive follows its maker's rule and nothing else
def lift(kg,start,G,C,case="stair_up",T=240,dt=.25):
    """share of the ordered peak current the warmer drive still lets through. The loss follows the current to the power 1.5 (between switching and conduction, assumed) above its idle"""
    s=H.stage_now(D.cases()[case],kg); k=H.FIELD["board_K_W"]; idle=D.stage()["P_idle"]*LOSS; x={j:1. for j in s}; Tp=start; o=[]
    for n in range(int(T/dt)):
        P={j:idle+(LOSS*s[j][0]-idle)*x[j]**1.5 for j in s}
        for j in s: x[j]+=(min(1.,H.board_amps(Tp+k*P[j])/s[j][1])-x[j])*.05            # damped: the board itself has some seconds of its own
        Tp+=dt*(sum(P.values())-G*(Tp-ROOM-WARM_IN))/C; o.append(min(x.values()))
    o=np.array(o); f=lambda q:round(float(np.argmax(o<q)*dt),1) if (o<q).any() else None
    return dict(plate_C=round(start,1),under_95_pct_after_s=f(.95),under_50_pct_after_s=f(.5),under_20_pct_after_s=f(.2),left_after_15_s=round(float(o[int(15/dt)-1]),2),left_after_60_s=round(float(o[int(60/dt)-1]),2),left_at_the_end=round(float(o[-1]),2))
def main():
    C=lump(); o=dict(kind="computed",assumed=dict(loss_sure=LOSS_SURE,reading_K=READ_K,room_C=ROOM,inlet_over_room_K=WARM_IN,stage_loss_factor=LOSS,W_K_good=GOOD,W_K_dead=DEAD),lump_J_K=round(C,1),dead={},half={},loss_known_only_to_30_pct={})
    for c in("level_1.25","stair_up"):
        for kg in(60,80,100):
            n=f"{c}, {kg} kg"; o["dead"][n]=one(c,kg,DEAD,C); o["half"][n]=one(c,kg,.30,C); o["loss_known_only_to_30_pct"][n]=one(c,kg,DEAD,C,.30)
    o["absolute_sensor_error_Pa"]={n:fooled(*q) for n,q in GAIT.items()}; o["absolute_sensor_error_Pa"]["any stride from 0.8 to 3 s, with the stairs' rise and height, worst"]=max((fooled(.29,.34,2.,v) for v in np.arange(.8,3.05,.1)),key=lambda d:d["sum"]); o["to_the_60_pct_line_Pa"]=round(.4*air(k=.7)["suction_Pa"],1)
    o["gaiter_off_on_a_stair"]={}
    for kg in(80,100):
        warm=ROOM+WARM_IN+one("level_1.25",kg,GOOD,C)["W"]/GOOD
        for lab,T0 in(("plate as cool as the air",ROOM+WARM_IN),("after long level walking with good air",warm),("after an hour of standing without air, as open_back.py starts",56.)):
            for g,G in(("no air",DEAD),("good air",GOOD)): o["gaiter_off_on_a_stair"][f"{kg} kg, {lab}, {g}"]=lift(kg,T0,G,C)
    o["suction_full_speed"]={n:{lab:air(k=k,**q) for lab,k in(("unlucky fans",.7),("middle",.85),("as printed",1.))} for n,q in FAULT.items()}; o["sensor"]=ST; g=np.linspace(.02,1.,99); o["exits_left_open_when_the_60_pct_warning_comes"]={lab:round(float(next(x for x in g if air(k=k,exits=x)["suction_Pa"]>=.6*air(k=k)["suction_Pa"])),2) for lab,k in(("unlucky fans",.7),("as printed",1.))}
    return o
if __name__=="__main__":
    o=main(); (H_/"noair.json").write_text(json.dumps(o,indent=1)); print(o["lump_J_K"])
    for k in("dead","half","loss_known_only_to_30_pct"):
        for n,v in o[k].items(): print(k,n,v)
    for n,v in o["suction_full_speed"].items(): print(n,v)
    print(o["to_the_60_pct_line_Pa"])
    for k in("absolute_sensor_error_Pa","gaiter_off_on_a_stair"):
        for n,v in o[k].items(): print(n,v)
    print(o["exits_left_open_when_the_60_pct_warning_comes"])
