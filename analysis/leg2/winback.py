"""Why the knee gives too little on evening stairs, what would win it back, and the old leg under the same drive board limit.
python winback.py            winback.json and the ranked list (a few minutes; FARM_CPUS sets the processes)
python winback.py --check    the stored file, first row
100 kg, 10 % charge, room 30 C, after an hour on the level at 1.25 m/s (1.51 Nm/kg asked), in long trousers, then stairs without a pause. Each change is tried alone, then the best together. Stages on their own plate in air unless the row says otherwise; its 0.4 W/K for both stages is ASSUMED.
Bigger motor: TQ ILM70x10 from the maker's table (DRVA_DB_Servo-Kits_ILM_EN_Rev0414): 69 mm across, not 50, so it does not fit the leg as drawn; its drag is taken as the small one's: assumed. Computed, nothing built."""
import sys,json,os
import multiprocessing as mp,numpy as np
import leg,drive as D,heat as H,motor as M,electric as E,evening as V
from leg import HERE
M_,CH=100,10; TIMES=(.25,1.,3.,10.); BIG="ILM70x10 star-parallel"
_m=M.motor
def motor(wiring="delta-parallel",peak=1.):
    if wiring!=BIG: return _m(wiring,peak)
    kT,I=.055,2.13/.8/.055; return dict(wiring=wiring,kT=kT,R=.118/2,L=228e-6/2,p=10,J=.196e-4,psi=kT/1.5/10,I20=I,Ipk=I*peak)      # published, Rev0414 pages 2 and 3
M.motor=motor
# q: words for drive.run; w: wiring; way: heat paths laid over the drawn ones; plate: W/K to the room; comb: share of the drawn resistance chip to plate; loss: stage losses times; margin of the board's cut
BASE=dict(q={},w=V.STAR,plate=.4,on_frame=False,comb=1.,loss=1.,margin=None,field=False,blow=None,shape={},age=1.5,wire=None,charge=None,rest_ankle=False,weaken=1.,foil=False,push=1.51,frame_rule=None)       # field: both stages on the ribbed field in the shin; blow: l/s of the blower, 0 when it is dead, None without one and without a guard; shape: words laid over heat.FLOW; age: resistance over a new P26A cell; wire: ohm of leads and board; rest_ankle: its motor off on stairs; weaken: current against the magnets allowed; push: Nm/kg asked in the hour before; frame_rule: C between which a frame behind its guard cuts the ankle's motor, so that the knee keeps a cool can: our rule for the software
_S=dict(circles=True,low_cm2=0.,top_cm2=76.,top_frame_cm2=114.,cap_cm2=30.,wide=.050,high=.235,fan_W=2.,plate=True,zones=True,top_gap=.006,inside=True,line=True,inlet_cloth_K=5.)      # the leg as decided on 24 December: one line, in high at the front, stages' block, cans, then behind the guards from the fans at z 443 down to 170, back in to the ankle can, out at the heel; joints behind hollow caps (6a0df59)
_C0=dict(foil=True,field=True,blow=1.0,loss=1.45,shape=_S,push=1.2)       # rows with C in front: the leg as chosen, 1.0 l/s, the hour before at 1.2 Nm/kg
G=lambda **k:dict(knee=dict(k))
ROWS={"as decided, stages still on the frame":dict(on_frame=True),"as decided, stages on their own plate, 0.4 W/K":{},
 "maker's margin 25 K instead of 7 on the boards":dict(margin=25.),
 "plate twice as good, 0.8 W/K":dict(plate=.8),"plate four times as good, 1.6 W/K":dict(plate=1.6),
 "chips pressed twice as well (both faces of the board)":dict(comb=.5),
 "board losses halved (larger transistors, a larger board)":dict(loss=.5),
 "board losses 1.45 times higher (the other published table)":dict(loss=1.45),
 "knee motor in delta, ankle in star":dict(w=dict(knee=V.DELTA,ankle=V.STAR)),
 "twelve cells instead of ten (44 V, 50 V full)":dict(q=dict(cells=12)),
 "two strings of ten cells (twice the pack)":dict(q=dict(strings=2)),
 "fresh cells: no ageing of their resistance":dict(young=True),
 "bigger knee motor, ILM70x10 (does not fit as drawn)":dict(w={"knee":BIG,"ankle":V.STAR}),
 "drives held off, cans to the shells":dict(way="held off"),
 "blower 1.0 l/s, whole height and cans; losses 1.45":dict(field=True,blow=1.0,loss=1.45,shape=_S),"blower 3 l/s, whole height and cans; losses 1.45":dict(field=True,blow=3,loss=1.45,shape=_S),"blower 1.0 l/s, the hour before at 1.2 Nm/kg":dict(field=True,blow=1.0,loss=1.45,shape=_S,push=1.2),"blower 1.0 l/s, ankle not cut for a warm frame":dict(field=True,blow=1.0,loss=1.45,shape=_S,frame_rule=(400.,500.)),"C chosen leg, 60 % charge":dict(_C0,charge=60),"C chosen leg, 30 % charge":dict(_C0,charge=30),"C larger cells 21700, 0.6 of the resistance (assumed), +0.2 kg":dict(_C0,age=.9),"C two strings of ten, +0.52 kg":dict(_C0,q=dict(strings=2)),"C twelve cells, +0.1 kg":dict(_C0,q=dict(cells=12)),"C half the resistance in leads and board (15 mOhm)":dict(_C0,wire=.015),"C ankle motor off while climbing":dict(_C0,rest_ankle=True),"C no current against the magnets":dict(_C0,weaken=0.),"C knee in delta":dict(_C0,w=dict(knee=V.DELTA,ankle=V.STAR)),"C rested leg, no walk before":dict(_C0,rested=True),
 "blower arrangement with the blower dead":dict(field=True,blow=0,loss=1.45),"field in the shin, no blower, no guard; board losses 1.45":dict(field=True,loss=1.45)}
def opt(d): return {**BASE,**d}
def merged(*names):
    o=opt({}); 
    for n in names:
        if n=="*24": o["q"]=dict(o["q"],cells=12,strings=2); continue
        for k,v in ROWS[n].items(): o[k]={**o[k],**v} if k=="q" else v
    return o
def paths(o):
    W=H.drawn_ways(); p=dict(W[V.PATHS])
    if o.get("way"): p=dict(W[next(k for k in W if k.startswith("held off by 1 mm, both drives to the front shells, ankle"))])
    if o["foil"]:                                                      # metallised film behind the calf shell, 186 cm2 of it (covers' owner), taken as seeing the cans like the rest of the shell, aged and dusty: heat.FLOW foil_e, assumed; radiation from the cans to that shell only
        e=H.EPS[H.FACE["covers"]]; g=lambda x:1/(1/.85+1/x-1); r=1-min(1.,H.FLOW["foil_cm2"]*1e-4/H.shape()["A_calf"])*(1-g(H.FLOW["foil_e"])/g(e)); s="calf_shell"; p.update({(j+"_housing",s):(p.get((j+"_housing",s),(1,0))[0]*r,p.get((j+"_housing",s),(1,0))[1]) for j in("knee","ankle")})
    if o["field"]: return p
    if not o["on_frame"]: p.update({("stage","frame"):(.1,0),("stage","room"):(1,o["plate"])})
    return p
def reads(o,j,W,T): 
    if o["field"]: return T[6]+H.FIELD["board_K_W"]*o["comb"]*(W*o["loss"]+(H.EXTRA["stage"] if j=="knee" else 0.))
    a,b,c,R=H._net(j); W=W*o["loss"]; off=not o["on_frame"]; x=T[6]+W*R*(o["comb"]-1) if off else T[4]+W*R*o["comb"]; return a*x+b*T[7]+c*W*(.5+.5*o["comb"])
def share(o,r,j): return min(1.,H.board_amps(r,o["margin"])/M.motor(o["w"][j] if isinstance(o["w"],dict) else o["w"])["Ipk"])
class at:
    """room, wind, paths and loss factor for a while"""
    def __init__(s,o,room=30.,cloth=False): s.o,s.room,s.cloth=o,room,cloth
    def __enter__(s): s.keep=H.ROOM,dict(H.ENV),dict(H.FLOW),D.WIRE_R,D.A['weaken']; D.WIRE_R=s.o['wire'] or D.WIRE_R; D.A['weaken']=s.o['weaken']; H._Q.clear(); H.FLOW.update(s.o["shape"]); H.ROOM=float(s.room); H.ENV.update(stage_x=s.o["loss"],cloth=s.cloth,field=s.o["field"],blow=s.o["blow"]); H.WHATIF.clear(); H.WHATIF.update(paths(s.o)); D.pack.__defaults__=(10,1. if s.o.get("young") else s.o["age"],1)
    def __exit__(s,*a): H.ROOM=s.keep[0]; H.ENV.clear(); H.ENV.update(s.keep[1]); H.FLOW.update(s.keep[2]); D.WIRE_R=s.keep[3]; D.A['weaken']=s.keep[4]; H._Q.clear(); H.WHATIF.clear(); D.pack.__defaults__=(10,1.5,1)
def go(o,case,m,charge,minutes,T,start=None,v=1.25,dt=15.,copper=True,board=True,touch=True,rest=False,f0=None):
    """the leg over so many minutes with every limit cutting back: lumps, board temperatures, the shares of current left and by which limit"""
    C=np.array([H.shape()["C"][n] for n in H.NODE]); T=np.array(T,float); r=dict(start or dict(knee=H.ROOM,ankle=H.ROOM)); n=max(1,int(round(minutes*60/dt))); f=dict(f0 or dict(knee=1.,ankle=1.)); S=None
    for k in range(n+1):
        if S is None or k%6==0: A,b=H.matrix(H.ours(T,v)); S=np.linalg.inv(np.diag(C/dt)+A)
        lim={j:dict(copper=H.fade(T[i]) if copper else 1.,touch=(H.fade(H.SENSOR() if getattr(H,"SENSOR",None) else T[4],o["frame_rule"] or H.FADE_FRAME) if touch and j=="ankle" else 1.),board=share(o,r[j],j) if board else 1.) for j,i in(("knee",0),("ankle",2))}
        f={j:.7*f[j]+.3*min(lim[j].values()) for j in f} if k or f0 else {j:min(lim[j].values()) for j in f}
        W,z=H.watts(case,m,T,o["w"],charge,**dict(o["q"],peak={j:(.02 if rest and j=='ankle' else max(f[j],.02)) for j in f}))
        if k==n: return T,r,lim,z,f
        T=S@(C/dt*T+b+W); a=1-np.exp(-dt/V.TAU); r={j:r[j]+a*(min(reads(o,j,D.mean(z[j]["Pst"]),T),150.)-r[j]) for j in r}
def climb(o,m=M_,charge=CH,room=30.,cloth=True,times=TIMES,**lims):
    charge=o['charge'] or charge
    with at(o,room,cloth):
        T,r,_,_,_=go(o,(V.CASES["level_1.25"] if o["push"]==1.51 else D.soft(V.CASES["level_1.25"])),m,60,.1 if o.get("rested") else 60,np.full(H.NL,float(room)),dt=20.); out=dict(boards_at_the_foot_C={j:round(float(x)) for j,x in r.items()},frame_C=round(float(T[4]))); s=0.; f=0
        for t in times:
            T,r,lim,z,fr=go(o,V.CASES["stair_up"],m,charge,t-s,T,r,v=.5,dt=5.,rest=o['rest_ankle'],**lims); s=t; g=V.worst(z["knee"] and z,"knee"); a=V.worst(z,"ankle"); w=min(lim["knee"],key=lambda k:lim["knee"][k]); out[f"{t:g} min"]=dict(knee_Nm=g["given_there_Nm"],asked=g["peak_asked_Nm"],most_short_Nm=g["most_short_Nm"],bites=w if lim["knee"][w]<.98 and g["most_short_Nm"]>1 else ("nothing" if g["most_short_Nm"]<=1 else g["why"]),board_C=round(float(r["knee"])),winding_C=round(float(T[0])),share=round(float(fr["knee"]),2),ankle_Nm=a["given_there_Nm"],ankle_asked=a["peak_asked_Nm"])
        z=D.run(D.soft(V.CASES["level_1.25"]),80,60,90.,90.,o["w"],**o["q"])["knee"]; y=D.run(D.soft(V.CASES["level_1.25"]),m,60,90.,90.,o["w"],**o["q"])["knee"]; out["knee_on_the_flat_W"]={"80 kg copper":round(D.mean(z["Pcu"]),1),"80 kg all":round(D.mean(z["Pcu"]+z["Prub"]+z["Pst"]),1),f"{m} kg copper":round(D.mean(y["Pcu"]),1)}
        return out
def alone(o):
    """each limit by itself: the moment after 1 and 10 minutes when only it cuts"""
    off=dict(copper=False,board=False,touch=False); return {n:{t:climb(o,times=(float(t),),**{**off,**d})[f"{t} min"]["knee_Nm"] for t in("1","10")} for n,d in(("battery and voltage only",{}),("with the winding's limit",dict(copper=True)),("with the drive board's limit",dict(board=True)))}
def old_leg():
    """the first leg of this project under our board rule, by its own solver: kept numbers, its programs are in the history (old_leg.json says where)"""
    return json.load(open(HERE+"/old_leg.json"))["under_our_board_rule"]
def swing_check():
    """one stride of a published powered knee (same motor size, 12 x 5 screw, one wearer of 72.5 kg), by our solver and as they measured it. Both without the idle draw of the electronics: they subtracted it, so do we. "scaled": able people's moments, all scaled to their 29 Nm; "their peaks": stance to their 29 Nm, swing to their 8.4 and 6.3 Nm"""
    c=D.cases(); st=D.stage(); m=M.motor("delta-serial"); s=D.params("knee",m,40.); s[0]=.005; s[20]=0.; s[8],s[9]=D.eta(12.5,5.); r=np.full(101,35*.005/2/np.pi); n=2*np.pi/.005; o={}; sw=np.arange(101)>=62
    for v,k,all_,meas in((.8,"level_0.8",14.7,[-.003,.04]),(1.2,"level_1.25",14.3,[-.21,.21])):
        q0=D.demand(c[k],"knee",72.5); dt=q0["T"]/100
        for how in("scaled","their peaks"):
            q=dict(q0); t=q["tj"]*29/q["tj"].max()
            if how=="their peaks": u=q0["tj"]; hi,lo=max(u[sw].max(),1e-6),max(-u[sw].min(),1e-6); a,b=(8.4,6.3) if hi>lo else (6.3,8.4); t=np.where(sw,np.where(u>0,u*a/hi,u*b/lo),t)
            P=np.array([D.power(np.ascontiguousarray(np.vstack([t,r,q["w"],q["w"]*r*n,q["ac"]*r*n])),s,i,1.,29.)[0] for i in range(101)])-st["P_idle"]; w=t*q["w"]
            f=lambda y:round(float(y.sum()*dt),2); o[f"{v} m/s, {how}"]=dict(swing_ours_J=f(P[sw]),swing_measured_J=meas,swing_work_at_the_joint_J=f(w[sw]),stride_ours_J=f(P[:100]),stride_measured_J=all_,missing_W=round((all_-f(P[:100]))/q["T"],1),stride_s=round(q["T"],2))
    return dict(o,source="https://pmc.ncbi.nlm.nih.gov/articles/PMC13015942/",note="moments and motion inside stance are able people's, theirs are only drawn, not listed")
def job(a):
    k,x=a
    try: return k,(climb(merged(*x)) if isinstance(x,tuple) else climb(opt(x)) if k!="alone" and k!="old" else alone(opt({})) if k=="alone" else old_leg())
    except Exception as e: return k,dict(error=f"{type(e).__name__}: {e}"[:300])
_A="two strings of ten cells (twice the pack)"; _B="bigger knee motor, ILM70x10 (does not fit as drawn)"; _P="plate twice as good, 0.8 W/K"
# a longer knee crank (62 mm stops the knee at 96 degrees) and other leads are out: drives' owner, crank.py and leadtrade.py
SETS={"bigger motor + two strings":(_B,_A),"bigger motor + two strings + plate 0.8":(_B,_A,_P)}
def main():
    jobs=[(k,x) for k,x in ROWS.items()]+[(k,x) for k,x in SETS.items()]+[("alone",{}),("old",{})]
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",3))) as p: R=dict(p.imap_unordered(job,jobs,chunksize=1))
    z=D.run(V.CASES["level_1.25"],80,60,90.,90.,V.STAR)["knee"]; w=np.abs(z["wm"]); sw=slice(62,101); f=lambda y:round(float(np.trapezoid(y[sw])/100),1)
    drag=dict(swing_of_a_published_knee=swing_check(),swing_W=dict(all_rubbing=f(z["Prub"]),preload_and_constant_drag=f((D.A["T_pre"]+D.A["T_h"])*w),growing_with_speed=f(D.A["c_e"]*w*w)),anchor="a powered knee with the same motor size, two rolling bearings and a ball screw takes 1.1 Nm to turn by hand, cogging included: https://pmc.ncbi.nlm.nih.gov/articles/PMC13015942/ ; our constants give, for its ratio of 35, the number below",ours_for_it_Nm=next(c["ours"] for c in D.validate() if c["what"].startswith("torque to push")),measured_Nm=1.1,still_assumed="the part that grows with speed (fitted to the sheet's best efficiency, 87 %), and wipers and our own bearings")
    return dict(made_from=leg.fingerprint(),kind="computed",kg=M_,charge=CH,rows={k:R[k] for k in ROWS},together={k:R[k] for k in SETS},each_limit_alone=R["alone"],old_leg=R["old"],drag=drag)
def check():
    F=json.load(open(HERE+"/winback.json")); bad=[]; k="as decided, stages on their own plate, 0.4 W/K"; a=climb(opt({}),times=(.25,1.)); s=F["rows"][k]
    for ok,x in((F["made_from"]==leg.fingerprint(),"winback.json is from the solids as they are now"),(abs(a["1 min"]["knee_Nm"]-s["1 min"]["knee_Nm"])<1.,f"knee after a minute {a['1 min']['knee_Nm']} Nm as stored"),(not any("error" in v for v in {**F['rows'],**F['together'],'old':F['old_leg']}.values()),"no row broke")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/winback.json","w"),indent=1,default=float)
    for n in("rows","together"):
        print(n)
        for k,v in sorted(o[n].items(),key=lambda x:-x[1].get("1 min",{}).get("knee_Nm",0)): print(f"  {k:62s}",v.get("error") or " | ".join(f"{t:g} min {v[f'{t:g} min']['knee_Nm']:.0f} ({v[f'{t:g} min']['bites']}, board {v[f'{t:g} min']['board_C']}, winding {v[f'{t:g} min']['winding_C']})" for t in TIMES))
    print("each limit alone",o["each_limit_alone"]); print("old leg",o["old_leg"]); print("drag",o["drag"])
