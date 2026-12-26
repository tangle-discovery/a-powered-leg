"""The one rule that cuts the ankle motor for a warm surface: between which temperatures of the side frames' own sensor the current falls.
python touch_rule.py            touch_rule.json, about two minutes; then drive.py writes it into drive.json
python touch_rule.py --check    the file; and that nobody holds a second rule: drive.json, states.json, walker/src/legdata.js, the sums here
A hand meets the guard: 60 C for less than a minute (plastic, touch.py). No sensor sits on the guard. The leg reads the ring lug on each side frame (v2 boards/heat_lug, 15 mm from the ankle's trunnion), so the rule is a temperature THERE. full.py's leg, spot.py's solved sheets: lug and warmest place of the right guard at the same moment. The current falls to nothing where the guard would come to 60 in a room of 30 C, for whichever push gets there first, rounded down; it starts 3 K lower. Knee: never cut, it carries the wearer.
Not held, and said so: rooms over 30 C; stairs straight after an hour's walk, where the knee's heat warms the guard and the ankle's cut hardly helps. Both are given in the file. A rule 5 K lower would hold both to within 0.1 K and cost 4 to 5 kg of the hour's weight. Metal: bare frame may be 51 C for a minute; it is warmer than that whenever the leg works hard, so no frame metal may be in reach with the guards on. Assumed: the lug reads the frame beside it without error. Computed, nothing built."""
import sys,json,re,os,math,multiprocessing as mp
import numpy as np
import leg
from leg import HERE,ROOT
WIDTH=3.; ROOM=30.; MAY=60.
def cross(z):
    """sensor where the guard's warmest place meets 60 C; z: rows (warmest, sensor) by rising weight"""
    z=sorted(z); return float(np.interp(MAY,*zip(*z))) if z[0][0]<=MAY<=z[-1][0] else None
CLAIM={1.2:68,1.51:57}          # kg: the written weights, from a trial run; full.py looks again at the weights it finds and stops the run's checks if the guard passes 60 there
def claims(U):
    """guard at the written weights, after the hour and on stairs straight after it, room 30 C, the rule at work. Claimed: five minutes without a stop, as far as the page's stairs figures go, some 25 floors; when it would pass 60 is given"""
    f=HERE+"/full.json"; kg={float(p):v["kg"] for p,v in json.load(open(f))["weight_to_write"].items()} if os.path.exists(f) else CLAIM
    return {f"{k} kg, hour before at {p} Nm/kg":climb((k,30,p,True))[1] for p,k in kg.items()}
def climb(j):
    """after an hour's walk, up the stairs: sensor and guard on the way; the last word: does the rule cut on the stairs too"""
    import full as U
    kg,room,p,cut=(*j,1.2,False)[:4] if len(j)<4 else j; W,H,B,S,F=U.W,U.H,U.B,U.S,U.F; o={**B.opt(B.ARR[B.BEST]),"push":p}; out={}; up=U.V.CASES["stair_up"]
    h=U.HOT[0]; U.HOT[0]=([0.,99.],[1.,1.]); H.ROOM=float(room)
    with W.at(o,room,True):
        T,r,*_=W.go(o,U.D.soft(U.V.CASES["level_1.25"]) if p==1.2 else U.V.CASES["level_1.25"],kg,60,60,np.full(H.NL,float(room)),dt=20.); s=0.
        for t in(0.,1.,3.,5.,7.,10.):
            if t: T,r,lim,z,f=W.go(o,up,kg,10,t-s,T,r,v=.5,dt=5.,touch=cut); s=t
            H.ours(T,.5); B.over(T,o,up,kg,.5); L=dict(metal="al",Tf=float(T[4]),q=[float(x)/2 for x in F.ours.q],Tin=S.STATE["into"],Q=U.AV["total"]*U.AV["share"]*U.WEAK,ho=S.STATE["ho"]); y=S.solve(L,{}); out[f"{t:g} min"]=dict(sensor=round(y["sensor"],1),guard_warmest=round(max(y["knee"]["face"],y["ankle"]["face"],y["elsewhere"]),1))
    U.HOT[0]=h; H.ROOM=30.; return f"{kg} kg, room {room:g}",out
def walker(U):
    """for the walking person's engine: its one frame stands for the place of the sensor. Conductances from the full sum's hour at 69 kg, 1.2 Nm/kg, fans at full"""
    H,D,B,V=U.H,U.D,U.B,U.V; o=B.opt(B.ARR[B.BEST]); c=D.soft(V.CASES["level_1.25"]); s=H.shape()
    with U.W.at(o,30,True):
        T=H.walk(c,69,60,dt=30.)[0]; H.ours(T,1.25); X=H.SENSOR(); q=H.watts(c,69,T)[0]; T20=H.walk(c,69,20,dt=30.)[0]
    Q=dict(knee=q[0]+q[1],ankle=q[2]+q[3]); g={"knee":(T[1]-X)/Q["knee"],"ankle":(T[3]-X)/Q["ankle"]}; R=(X-30)/(Q["knee"]+Q["ankle"]); C=s["C"]["frame"]+s["C"]["inside_air"]+.5*s["C"]["covers"]+s["C"]["stage"]
    x=np.full(5,30.); P=(q[0],q[1],q[2],q[3]); dt=2.; Cs=[s["C"][n] for n in("knee_winding","knee_housing","ankle_winding","ankle_housing")]
    for k in range(int(3600/dt)):
        if k==600: early=x.copy()
        a,b=(x[0]-x[1])/s["R_winding_knee"],(x[2]-x[3])/s["R_winding_ankle"]; e,f=(x[1]-x[4])/g["knee"],(x[3]-x[4])/g["ankle"]; x=x+dt*np.array([(P[0]-a)/Cs[0],(P[1]+a-e)/Cs[1],(P[2]-b)/Cs[2],(P[3]+b-f)/Cs[3],(e+f-(x[4]-30)/R)/C])
    return dict(knee_can_to_frame_K_per_W=round(g["knee"],2),ankle_can_to_frame_K_per_W=round(g["ankle"],2),frame_to_room_K_per_W=round(R,2),frame_J_per_K=round(C),miss_at_20_min_C=dict(knee=round(float(early[0]-T20[0]),1),ankle=round(float(early[2]-T20[2]),1)),miss_at_60_min_C=dict(knee=round(float(x[0]-T[0]),1),ankle=round(float(x[2]-T[2]),1)),valid="fans at full, room 30 C, trousers; frame means the place of the sensor")
def stair_max(st): return max(v["guard_warmest"] for k,z in st.items() if int(k.split()[0])<=80 for n,v in z.items() if float(n.split()[0])<=3)
def held(c):
    """highest guard within the claim, and the minute it passes 60 on endless stairs"""
    z=[(float(t.split()[0]),v["guard_warmest"]) for t,v in c.items()]; top=max(g for t,g in z if t<=5); return dict(highest_within_the_claim_C=top,passes_60_after_min=round(float(np.interp(MAY,[g for _,g in z],[t for t,_ in z])),1) if z[-1][1]>MAY else None)
def main():
    import full as U
    U.close(); K=(50,60,70,80,90); J=[(k,p,r) for r in(20.,30.,35.) for p in(1.2,1.51) for k in K]
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",4))) as P: q=dict(P.map(U.spot,J,1))
    at={f"room {r:g} C, {p} Nm/kg":cross([(v["warmest"],v["sensor"]) for (k,pp,rr),v in q.items() if (pp,rr)==(p,r)]) for r in(20.,30.,35.) for p in(1.2,1.51)}; to=float(math.floor(min(v for k,v in at.items() if k.startswith("room 30")))); U.H.FADE_FRAME=(to-WIDTH,to)
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",4))) as P: st=dict(P.map(climb,[(k,r) for k in(60,80,100) for r in(20,30)],1))
    hot=max(float(np.interp(to,*zip(*sorted((v["sensor"],v["warmest"]) for (k,pp,rr),v in q.items() if (pp,rr)==(p,35.))))) for p in(1.2,1.51))
    return dict(made_from=leg.fingerprint(),kind="computed",provisional_air=U.AIR["state"]!="final" or not U.AIR["released_by"],at_the_written_weights={k:dict(held(v),on_the_way=v) for k,v in claims(U).items()},sensor="ring lug on each side frame, v2 boards/heat_lug; the warmer of the two",cuts="ankle motor's current only, never the knee",falls_from_C=to-WIDTH,none_from_C=to,keeps="the guard's warmest place at 60 C or under in level walking, rooms up to 30 C",in_a_room_of_35_C_the_guard_may_reach_C=round(hot,1),guard_is_60_when_the_sensor_reads={k:round(v,1) if v else None for k,v in at.items()},guard_after_three_minutes_of_stairs_up_to_80_kg_C=stair_max(st),on_stairs_after_an_hours_walk=st,frame_metal_in_reach="none allowed: 51 C is passed",walker_heat=walker(U))
def rules():
    """every place that holds the rule, as (where, from, to)"""
    d=json.load(open(HERE+"/drive.json"))["walker"]["heat"]; o=[("drive.json",d["derate_frame_from_C"],d["derate_frame_to_C"])]
    s=json.dumps(json.load(open(HERE+"/states.json"))); o+=[("states.json",*map(float,m)) for m in re.findall(r'"what": "side frame, ring lug, C".*?"current_falls": \[([\d.]+), ([\d.]+)\]',s)]
    f=ROOT+"/walker/src/legdata.js"; t=open(f).read() if os.path.exists(f) else ""; a,b=(re.search(r'derate_frame_%s_C"?: ?([\d.]+)'%k,t) for k in("from","to")); o+=[("walker/src/legdata.js",float(a[1]),float(b[1]))] if a and b else []
    import heat as H,winback as W; o.append(("heat.py, all sums here",*H.FADE_FRAME)); r=W.BASE["frame_rule"]; o+=[("winback.py",*r)] if r else []; return o
def others():
    """the other limits, the same way: (where, what, from, to, what the sums use). The walking figure knows copper and frame only"""
    import heat as H; s={r["what"].split(",")[0]:r["current_falls"] for r in json.load(open(HERE+"/states.json"))["rules"] if "current_falls" in r}; b=(H.BOARD["stop_C"]-H.BOARD["margin_K"],H.BOARD["stop_C"]); d=json.load(open(HERE+"/drive.json"))["walker"]["heat"]
    o=[("states.json","motor's copper",*s.get("motor's copper",(0,0)),H.FADE),("states.json","drive board",*s["drive board's own thermistor"],b),("states.json","warmest cell (its upper end)",H.PACK_MAY-5,s["hottest cell"][1],(H.PACK_MAY-5,H.PACK_MAY)),("drive.json","motor's copper",d["derate_from_C"],d["derate_to_C"],H.FADE)]
    f=ROOT+"/walker/src/legdata.js"; t=open(f).read() if os.path.exists(f) else ""; a,c=(re.search(r'"?derate_%s_C"?: ?([\d.]+)'%k,t) for k in("from","to")); return o+([("walker/src/legdata.js","motor's copper",float(a[1]),float(c[1]),H.FADE)] if a and c else [])
def check():
    F=json.load(open(HERE+"/touch_rule.json")); w=(F["falls_from_C"],F["none_from_C"]); r=[(F["made_from"]==leg.fingerprint(),"touch_rule.json is from the solids as they are now")]+[((a,b)==w,f"{n}: {a:g} to {b:g} C, the rule is {w[0]:g} to {w[1]:g}") for n,a,b in rules()]
    r+=[((a,b)==tuple(w_),f"{n}, {q}: {a:g} to {b:g} C, the sums use {w_[0]:g} to {w_[1]:g}") for n,q,a,b,w_ in others()]
    for k,v in F["at_the_written_weights"].items(): r.append((v["highest_within_the_claim_C"]<=MAY,f"{k}: level and five minutes of stairs, room 30 C, guard {v['highest_within_the_claim_C']} C at most; endless stairs pass 60 after {v['passes_60_after_min']} minutes"))
    [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/touch_rule.json","w"),indent=1,default=float); [print(k,":",v) for k,v in o.items()]
