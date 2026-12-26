"""The full run: what the closed leg bears, how long it walks, what it gives on evening stairs, and both forecasts judged by it.
python full.py            full.json (for the farm: bash analysis/leg2/full_farm.sh; FARM_CPUS sets the processes)
python full.py --quick FILE   the same way through with 8 draws, into FILE and not into full.json: does it run on the solids as they are now?
python full.py --table FILE   only the list of assumed numbers, one at a time
python full.py --halves   full_halves.json: the air's figures at half and at 1.5
python full.py --check    the stored file; one weight again
The leg as decided: knee's top shut, no fan air on the knee motor (air owner), air shares of air_closed.json, frames 7075 as sheets of their true thickness, trunnions with ordinary grease 0.15 W/mK and discs in 0.03 mm of epoxy, aluminium calf wall under an outer cover, plate on glass-fibre washers, brake 3.8 W warm, boards 3.6 W, lips on the push tubes (seals.py, middle), boards' losses times 1.45. Guard: the warmest place solved (spot.py) on the right side, which gets less air; its ratio to the guard's mean is laid on every sum and solved again at the weight found.
Limits, draws and cases as in carries.py and minutes.py. Of the air's meshes the finest counts. Drawn too: the difference between them, the ankle can's film, the boards' watts. Computed, nothing built."""
import sys,json,os,time,multiprocessing as mp
import numpy as np
import leg,heat as H,drive as D,evening as V,winback as W,carries as B,margins as M,minutes as Q,onefan as N1,spot as S
from leg import HERE
F=S.F; T=S.T; P=S.P; K=F.K; AIR=json.load(open(HERE+"/air_closed.json")); ME=AIR["meshes"]; NAMES=("total","share","enter","G","s"); R_=lambda f:json.load(open(f"{HERE}/{f}.json"))
FINE=ME[min(ME,key=lambda k:float(k.split()[0]))]          # the finest mesh counts; what the coarser ones say differently goes into the draws
AV={k:float(FINE[k]) for k in NAMES}; WEAK=float(np.min([m["weaker_side"] for m in ME.values()])); lo=lambda k:min(m[k] for m in ME.values())/AV[k]; hi=lambda k:max(m[k] for m in ME.values())/AV[k]
B.SPREAD.update(air_share=(lo("share")*.95,min(hi("share")*1.05,1/AV["share"])),air_enter=(lo("enter")*.85,hi("enter")*1.15),can_film=(lo("G")*.8,hi("G")*1.25),can_warm=(.67,1.33),boards_W=(.85,1.25)); B.SPREAD["brake_W"]=(.75,1.15)          # ours, judged, around the meshes; brake 2.9 W cold to 3.9 with its switch
BRAKE,BOARDS=3.8,3.6; VARY=dict(plate=1.,can=1.,knee=0.); PLX=[1.]; HOT=[([0.,99.],[1.,1.])]; MIDFLOW=N1.net(*(B.MID[k] for k in("fan_x","filter_x","duct_x","rear_cm2"))); LIP=R_("seals")
def lips(): lead=.004/2/np.pi; return float(np.mean([(LIP[j+"_along_tube_N"][0]*LIP[j+"_along_tube_N"][1])**.5 for j in("knee","ankle")]))*lead
def air(x={},flow=1.): T.NOW.clear(); T.NOW.update(total=AV["total"]*flow,share=min(1.,AV["share"]*x.get("air_share",1.)),enter=AV["enter"]*x.get("air_enter",1.),G=VARY["can"]*AV["G"]*x.get("can_film",1.)*flow**.8,s=AV["s"]*x.get("can_warm",1.),knee=0.)
_m=B.moved
class moved(_m):
    """carries.py's draw, with the air's shares, the ankle can's film and the boards' watts in it"""
    def __enter__(s): _m.__enter__(s); air(s.x,s.x["flow_x"]/MIDFLOW if s.causes else 1.); D.A["P_board"]*=s.x.get("boards_W",1.); H.FLOW["field_x"]*=PLX[0]
    def __exit__(s,*a): _m.__exit__(s,*a); air()
def plate():
    """lays the released conductance of the stages' plate on heat.py's table, whose shape over the flow stays"""
    q,g=zip(*[(a[0],a[1]) for a in H.PLATE]); x=float(FINE["plate_W_K"])*VARY["plate"]; H.FLOW["field_x"]/=PLX[0]; PLX[0]=(x/float(np.interp(1.,q,g)))**(1/.7); H.FLOW["field_x"]*=PLX[0]; H._Q.clear(); return x
def close():
    """lays the closed leg over heat.py and all that reads it"""
    F.ready(); P.NOWJ[0]="ordinary"; F.put("7075 as now","x"); H.BRAKE["W"]=BRAKE; D.A["P_board"]=BOARDS; D.A["T_pre"]+=lips(); S.BRAKE[0]=BRAKE; Q.W_.update(electronics=BOARDS,brake_walking=(BRAKE+.12)/.9); H.COVER=lambda:K.ours.cover_C; H.SENSOR=lambda:float(F.ours.near[1]); B.moved=moved; B.ARR={B.BEST:B.ARR[B.BEST]}; S.AIR["closed"]=dict(AV); air(); plate(); o=H.ours
    def ours(t,v=0.,trousers=None):
        G=o(t,v,trousers); G["ankle_housing","inside_air"]=0.; G["knee_housing","room"]=G.get(("knee_housing","room"),0.)+VARY["knee"]; now=H.ours
        if getattr(now,"guard_C",None) is not None: now.guard_C=H.ROOM+(now.guard_C-H.ROOM)*float(np.interp(now.guard_C-H.ROOM,*HOT[0]))
        return G
    H.ours=ours; H._Q.clear(); H._S.clear(); HOT[0]=([0.,99.],[1.,1.])
def spot(j):
    """the guard's warmest place and the frame sensor's reading, solved: kg, push, room"""
    kg,p,room=(*j,30.)[:3]; R0,row=H.ROOM,M.row; H.ROOM=room; M.row=lambda *a,**k:row(*a,**{**k,"room":room}); h=HOT[0]; HOT[0]=([0.,99.],[1.,1.])
    try: L=S.loads((kg,0.,p,WEAK,"7075 as now","closed")); s=S.solve(L,{}); m=max(s["knee"]["face"],s["ankle"]["face"],s["elsewhere"]); return j,dict(guard_mean=round(L["guard_mean"],1),knee_trunnion=round(s["knee"]["face"],1),ankle_trunnion=round(s["ankle"]["face"],1),elsewhere=round(s["elsewhere"],1),warmest=round(m,1),ratio=round((m-room)/(L["guard_mean"]-room),3),sensor=round(s["sensor"],1),sensor_quick=round(float(F.ours.near[1]),1),limits_K={k:round(v,1) for k,v in L["limits"].items()})
    finally: HOT[0]=h; H.ROOM=R0; M.row=row; air()
def ratio(q):
    """how much warmer the guard's warmest place stands over the room than its mean, against that mean: upper edge of both pushes, straight between"""
    g=np.arange(10.,46.,5.); y=[]
    for p in(1.2,1.51): z=sorted((v["guard_mean"]-30,v["ratio"]) for (k,pp),v in q.items() if pp==p); y.append(np.interp(g,*zip(*z)))
    return g.tolist(),np.maximum(*y).tolist()
def middle(p): return p,B.heaviest([(k,M.row(k,x=B.MID,push=p)[1]) for k in(50,60,65,70,75,80,85,90,100)])
def judge(band,mid):
    """both forecasts against this run; written before it, not touched since"""
    a,b=R_("forecast"),R_("forecast_second")["expected_kg"]; o={}
    for p in("1.2","1.51"):
        w=band[p]["kg_5"]; f1=dict(best_guess={"1.2":66,"1.51":57}[p],between={"1.2":[61,72],"1.51":[55,59]}[p]); f2=b["weight_to_write_on_the_leg_95_of_100_draws"][p+" Nm/kg"]; fm=b["all_numbers_at_their_middle"][p+" Nm/kg"]; v=lambda x,r:"right" if r[0]<=x<=r[1] else f"wrong, {x-r[1]:+} kg above its range" if x>r[1] else f"wrong, {x-r[0]:+} kg below its range"
        o[p+" Nm/kg"]=dict(weight_found=w,first_forecast=dict(f1,verdict=v(w,f1["between"])),second_forecast=dict(f2,verdict=v(w,f2["between"])),middle_found=mid[p]["kg"],middle_forecast=fm,middle_verdict=v(mid[p]["kg"],fm),first_limit_found=mid[p]["bites"],first_limit_forecast={"1.2":"guard or board","1.51":"winding"}[p],first_forecast_said="guard over a trunnion",limit_verdict="right" if mid[p]["bites"] in {"1.2":("guard","own rule","board"),"1.51":("winding",)}[p] else "wrong")
    o["note"]="own rule: the leg cuts the ankle by its frame sensor so that the guard stays under 60 C (touch_rule.py, set after both forecasts); it counts as the guard. The first forecast's ranges are those reported with it; that the winding would come first at 1.51 was taken back before this run (gains.py, 24 December)"; return o
def stairs(j):
    kg,p,room=j; return j,W.climb({**B.opt(B.ARR[B.BEST]),"push":p},kg,10,room,True,(.25,1.,3.,10.))
def flight(j):
    """10 % charge, room 30, after an hour's walk at 1.2 Nm/kg and so many minutes of standing (rest None: no walk before, the whole leg as cool as the room): the push of both joints while climbing without end, every limit cutting back; for the lights and words of the leg (states.py)"""
    kg,rest=j; o={**B.opt(B.ARR[B.BEST]),"push":1.2}; up=V.CASES["stair_up"]; rows=[]
    with W.at(o,30.,True):
        t,r=np.full(H.NL,30.),dict(knee=30.,ankle=30.)
        if rest is not None: t,r,*_=W.go(o,D.soft(V.CASES["level_1.25"]),kg,60,60,t,dt=20.)
        if rest: t,_=H.stand(t,rest); r={k:W.reads(o,k,D.stage()["P_idle"],t) for k in r}
        cut=None
        for s in range(5,(301 if not rest else 61),5): t,r,lim,z,cut=W.go(o,up,kg,10,5/60,t,r,v=.5,dt=5.,f0=cut); rows.append((s,{k:(V.worst(z,k),min(lim[k],key=lim[k].get),min(lim[k].values())) for k in r}))
    d={}
    for k in("ankle","knee"):
        a=rows[0][1][k][0]["peak_asked_Nm"]; q=rows[-1][1][k]; d[k]=dict(asked_Nm=a,moment_under_95pct_s=next((s for s,x in rows if x[k][0]["given_there_Nm"]<.95*a),None),lowest_Nm=min(x[k][0]["given_there_Nm"] for _,x in rows),Nm_at={f"{s} s":x[k][0]["given_there_Nm"] for s,x in rows if s in(15,30,45,60,90,120,180,240,300)},limit_at_the_end=q[1] if q[2]<.98 else "battery and voltage" if q[0]["given_there_Nm"]<.95*a else None)
    return j,d
OWNERS=R_("gains")["owners_say"] if os.path.exists(HERE+"/gains.json") else {}
MOVES={"as decided":{},"ankle spring: same discs, 2 degrees earlier":dict(spring=2.),"ankle spring: 15 % stronger":dict(springx=1.15),"fans: 20 % more air":dict(flow=1.2),"push a tenth smaller (wearer's setting)":dict(push=.9)}          # the changes of gains.json that won something there, reckoned again on this leg and this air
def move(n):
    """what one change does to the heaviest hour, all numbers at their middle, and to the knee and ankle on evening stairs at 80 kg"""
    c=MOVES[n]; b=D.BASE["ankle"]; b0=dict(b); lv=V.CASES["level_1.25"]; t0=AV["total"]; x,y=b["parallel_curve"]
    try:
        b["parallel_curve"]=[[v-c.get("spring",0.) for v in x],[v*c.get("springx",1.) for v in y]]; V.CASES["level_1.25"]=dict(lv,mankle=np.asarray(lv["mankle"])*c.get("push",1.)); AV["total"]=t0*c.get("flow",1.); air(); H._Q.clear(); H._S.clear()
        s=flight((80,0))[1]; return n,dict(all_at_middle={str(p):middle(p)[1] for p in(1.2,1.51)},stairs_80_kg_Nm={j:{t:s[j]["Nm_at"][t] for t in("15 s","60 s","300 s")} for j in s},owner_says=OWNERS.get(n))
    finally: b.clear(); b.update(b0); V.CASES["level_1.25"]=lv; AV["total"]=t0; air(); H._Q.clear(); H._S.clear()
TOLD=dict(film_x="cooling air on frames and guards: heat passed, times the textbook rule",field_x="how freely the plate behind the motor boards gives its heat to the air, in the factor whose power 0.7 is the heat passed",fan_x="pressure of the fans, times the quoted curve",filter_x="resistance of the filter with dust in it, times a clean one",duct_x="resistance of the rest of the air's way",rear_cm2="opening at the frame's rear edge, cm2 a side",inner_h="air on the frames' inner faces",stage_losses="heat of the two motor boards, times 1.45 times the maker's fit (0.69 is the maker's fit itself)",board_K_W="how much warmer a motor board is than its plate, for each watt",drag_still="rubbing of the drives at a standstill: seals, grease, preload",drag_speed="rubbing that grows with speed",needle="rubbing of the needle bearings under load",screw_mu="friction in the ball screws",winding_to_can="resistance to heat from the copper to the motor's can",can_to_frame="how freely heat passes from the can into the frame, through grease and glue",cloth="thickness of still air the trousers hold",film="room air on covers and calf",inner_air="how freely the air inside the leg takes and gives heat",brake_W="power that holds the brake open while walking",emissivity="how well the leg's faces radiate",inlet_x="how much warmer than the room the air comes in under trousers, times 5 K",foil_x="how well the old foil behind the calf still reflects",air_share="share of the air that goes down behind the guards",air_enter="warmth of the plate that this air brings along",can_film="air on the ankle motor's can",can_warm="warmth of the plate in the air at the ankle motor",boards_W="power of main board and knee node")
BASE_=dict(brake_W=(BRAKE,"W"),boards_W=(BOARDS,"W"),inlet_x=(5.,"K over the room"),rear_cm2=(1.,"cm2"))
def lost():
    """the energy a published knee with the same motor took more than ours, as watts in our knee: J a stride (drive.json) over the stride's time"""
    c=next(c for c in R_("drive")["checked_on_others"] if "1.2 m/s" in c["what"]); return (c["measured"]-c["ours"])/V.CASES["level_1.25"]["T"]
def errs():
    """published misses of the model itself, and two assumptions no draw holds: (what, low, high, unit, how)"""
    m=[c["miss_pct"]/100 for c in R_("motor")["checks"] if c["what"].startswith("U8 motor") and c["unit"]=="K above the room"]; w=lost(); return {"motor's way for heat, copper to frame, wrong by what it misses on two published motors":(1/(1+max(m)),1/(1+min(m)),"times the resistance","motor"),"energy a published knee took more than ours at 1.2 m/s, as heat in our knee motor's copper":(0.,w,"W","copper"),"the same energy as heat in our knee's motor board":(0.,w,"W","board"),"fan air on the knee motor, counted as none":(0.,.15,"W/K","knee"),"the frame's sensor reads wrong by":(-2.,2.,"K","sensor")}
def lean(j):
    """the heaviest wearer with one assumed number at one end of its range and all others at their middle"""
    n,v,p=j; x=dict(B.MID); how=errs()[n][3] if n not in B.SPREAD else None; f0=H.FADE_FRAME
    try:
        if how is None: x[n]=v
        elif how=="motor": x.update(winding_to_can=v,can_to_frame=1/v)
        elif how=="copper": H.EXTRA["winding"]=v
        elif how=="board": H.EXTRA["stage"]=v
        elif how=="knee": VARY["knee"]=v
        else: H.FADE_FRAME=(f0[0]-v,f0[1]-v)          # reads 2 K too low: the current falls 2 K too late
        H._Q.clear(); H._S.clear(); return j,B.heaviest([(k,M.row(k,x=x,push=p)[1]) for k in(40,50,60,65,70,75,80,85,90,100,110)])
    finally: H.EXTRA.update(winding=0.,stage=0.); VARY["knee"]=0.; H.FADE_FRAME=f0; H._Q.clear(); H._S.clear()
def table(X):
    """every assumed number by itself, from one end of its range to the other: what it does to the weight. The list to judge us by"""
    e=errs(); J=[(n,v,p) for n in list(B.SPREAD)+list(e) for v in(B.SPREAD[n] if n in B.SPREAD else e[n][:2]) for p in(1.2,1.51)]; q=dict(X.map(lean,J,1)); m={p:middle(p)[1] for p in(1.2,1.51)}; rows=[]
    for n in list(B.SPREAD)+list(e):
        a,b=B.SPREAD[n] if n in B.SPREAD else e[n][:2]; b0,u=BASE_.get(n,(1.,"times")) if n in B.SPREAD else (1.,e[n][2]); d={str(p):[q[n,v,p]["kg"]-m[p]["kg"] for v in(a,b)] for p in(1.2,1.51)}
        rows.append(dict(number=TOLD.get(n,n),name=n if n in B.SPREAD else None,range=[float("%.3g"%(a*b0)),float("%.3g"%(b*b0))],we_count=float("%.3g"%(B.MID.get(n,1.)*b0)) if n in B.SPREAD else {"times the resistance":1.,"W":0.,"W/K":0.,"K":0.}[u],unit=u,kg_more_or_less_at_the_two_ends=d,most_kg=max(abs(x) for v in d.values() for x in v),**({"note":"at one end the leg carries not even 40 kg for the hour"} if any(q[n,v,p]["kg"]==0 for v in(a,b) for p in(1.2,1.51)) else {}),in_the_draws=n in B.SPREAD,first_limit_then={str(p):[q[n,v,p]["bites"] for v in(a,b)] for p in(1.2,1.51)}))
    rows.sort(key=lambda r:-r["most_kg"]); return dict(what="one assumed number at a time from one end of its range to the other, all others at their middle: change of the heaviest wearer for an unbroken hour, 30 C, trousers. Ranges are our judgement unless a link is named",heaviest_with_all_at_their_middle={str(p):v for p,v in m.items()},rows=rows,over_2_kg=[r["number"] for r in rows if r["most_kg"]>2],missing_W_of_the_published_knee=round(lost(),2))
def warmth(j):
    """what the surfaces and the air come to after the hour at one weight, middle case: for showing on the solids"""
    kg,p=j
    with moved(dict(B.MID)): r=B.walk(kg,B.ARR[B.BEST],30,True,p,"hour",x=dict(B.MID),full=True); return j,dict(kg=kg,push_Nm_per_kg=p,room_C=30.,air_in_C=30.+W._S.get("inlet_cloth_K",0.),after_the_hour_C=r["T"],guard_warmest_C=r["touched_C"],air_out_C=r.get("out_C"),frame_sensor_C=round(H.SENSOR(),1))
def main(quick=False):
    n=int(os.environ.get("FARM_CPUS",4)); fork=mp.get_context("fork"); t=time.time(); close(); say=lambda *a:print(f"[{time.time()-t:.0f} s]",*a,flush=True)
    if quick: B.N=B.MANY=8; B.draws.__defaults__=(8,B.FLAT)
    o=dict(made_from=leg.fingerprint(),kind="computed",provisional=AIR["state"]!="final" or not AIR["released_by"],air=dict(state=AIR["state"],commit=AIR.get("commit"),case=AIR.get("case"),published_miss=AIR.get("published_miss"),last_refinement_changes_pct=AIR.get("last_refinement_changes_pct"),note=AIR["note"],released_by=AIR["released_by"],finest_mesh=AV,meshes=ME,weaker_side=WEAK),counted=dict(brake_W=BRAKE,boards_W=BOARDS,lips_Nm_at_the_motor=round(lips(),5),knee_can_fan_air=0),spread=dict(B.SPREAD))
    with fork.Pool(n) as X: q=dict(X.map(spot,[(k,p) for p in(1.2,1.51) for k in(50,60,70,80,90)],1))
    HOT[0]=ratio(q); o["guard_warmest_over_mean"]=dict(used=HOT[0],by="K of the guard's mean over the room, ratio; the larger of both pushes",solved={f"{k} kg, {p}":v for (k,p),v in q.items()}); say("guard",HOT[0])
    with fork.Pool(n) as X: mid={str(p):v for p,v in X.map(middle,(1.2,1.51))}
    say("middle",mid); c=B.main(); [o.update({k:c[k]}) for k in("draws","draws_chosen_way_30_C","hour","day","evening_stairs","band")]; key=lambda p,r=30,f="":f"{B.BEST}{f} | room {r}, trousers, {p} Nm/kg"; band={str(p):c["band"][key(p)] for p in D.PUSH}; say("draws")
    o["weight_to_write"]={p:dict(kg=v["kg_5"],sure_between=v["kg_5_sure_between"],middle_of_draws=v["kg_50"],all_at_middle=mid[p],speed_rubbing_flat_in_the_factor=c["band"][key(p,f=", speed rubbing drawn flat in the factor")]["kg_5"],room_20=c["band"][key(p,20)]["kg_5"]) for p,v in band.items()}
    ks=sorted({(max(v["kg_5"],40),float(p)) for p,v in band.items()}|{(mid[p]["kg"],float(p)) for p in mid})
    with fork.Pool(n) as X:
        o["guard_solved_again_at_the_weights_found"]={f"{k} kg, {p}":v for (k,p),v in X.map(spot,ks,1)}; own={f"{k} kg, hour before at {p} Nm/kg, room 30":v for (k,p,_),v in X.map(stairs,[(max(v["kg_5"],40),float(p),30) for p,v in band.items()],1)}
    o["evening_stairs_at_the_weight_on_the_leg"]=own; o["warmth_after_the_hour"]={f"{k} kg, {p}":v for (k,p),v in map(warmth,[(max(v["kg_5"],40),float(p)) for p,v in band.items()])}; import touch_rule as TR
    with fork.Pool(n) as X: o["guard_at_the_written_weights"]={f"{k} kg, hour before at {p} Nm/kg":dict(TR.held(v),on_the_way=v) for (k,p),(_,v) in zip([(max(v["kg_5"],40),float(p)) for p,v in band.items()],X.map(TR.climb,[(max(v["kg_5"],40),30,float(p),True) for p,v in band.items()],1))}
    o["judged"]=judge(band,mid); say("stairs, forecasts")
    with fork.Pool(n) as X: fl=X.map(flight,[(k,q) for q in(0,None) for k in(60,70,80,90,100)]+([] if quick else [(k,s) for k in(80,90,100) for s in(5,10,20)]),1)
    o["stairs_by_weight"]=dict(case="10 % charge, room 30 C, trousers, fans at full, straight after an hour's walk at 1.2 Nm/kg; middle case; the knee is never cut for warmth",rows={f"{k} kg"+(f", then {s} min standing" if s else ", rested, no walk before" if s is None else ""):v for (k,s),v in fl}); say("flights")
    with fork.Pool(n) as X: o["what_moves_it"]=dict(X.map(move,MOVES,1)); o["assumed_numbers"]=table(X)
    q=V.one("stairs_up",100,10,(72.,105.)); o["old_question"]=dict(what="100 kg, stairs up, 10 % charge, windings 72 and 105 C, no limit but battery and motor",old_leg_gave_Nm=99,old_leg_was_asked_Nm=121,knee=D.gap(q,"knee"),ankle=D.gap(q,"ankle")); o["stumble"]=dict(V.stumble(),source=V.STUMBLE["source"])
    if quick: Q.N=Q.MANY=2; Q.KG=(60,80)
    m=Q.main(); o["minutes"]={k:m[k] for k in("cells","battery_alone","against_published","watts_assumed")}; say("minutes")
    return o
CASES_={"as counted":{},"plate at half":dict(plate=.5),"plate at 1.5":dict(plate=1.5),"ankle motor at half":dict(can=.5),"ankle motor at 1.5":dict(can=1.5),"knee motor 0.15 W/K, we count 0":dict(knee=.15),"knee motor 0.075":dict(knee=.075),"knee motor 0.225":dict(knee=.225),"all at half":dict(plate=.5,can=.5),"all at 1.5, knee motor 0.225":dict(plate=1.5,can=1.5,knee=.225)}
def half(n):
    VARY.update(dict(plate=1.,can=1.,knee=0.),**CASES_[n]); air(); g=plate(); H._S.clear(); r={str(p):middle(p)[1] for p in(1.2,1.51)}; s={k:flight((k,0))[1] for k in(80,100)}
    return n,dict(plate_W_K=round(g,2),ankle_motor_W_K=round(AV["G"]*VARY["can"],2),knee_motor_W_K=VARY["knee"],all_at_middle_kg=r,stairs={k:{j:{t:v[j]["Nm_at"][t] for t in("15 s","60 s","180 s","300 s")} for j in v} for k,v in s.items()})
def halves():
    """the air owner's figures are unproven: what hangs on each, at half and at one and a half"""
    close()
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",4))) as X:
        q=dict(X.map(spot,[(k,p) for p in(1.2,1.51) for k in(50,60,70,80,90)],1)); HOT[0]=ratio(q)
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",4))) as X: return dict(made_from=leg.fingerprint(),kind="computed",note="middle case, not the weight to write; the guard's warmest place keeps its ratio to the mean",rows=dict(X.map(half,CASES_,1)))
def show(o):
    print("PROVISIONAL AIR" if o["provisional"] else "final air"); [print("weight",p,v) for p,v in o["weight_to_write"].items()]; print("guard",o["guard_warmest_over_mean"]["used"],{k:v["warmest"] for k,v in o["guard_solved_again_at_the_weights_found"].items()})
    for k,v in {**o["evening_stairs"],**o["evening_stairs_at_the_weight_on_the_leg"]}.items(): print("stairs",k,"|",*[f"{t}: knee {v[t]['knee_Nm']} of {v[t]['asked']} ({v[t]['bites']}), ankle {v[t]['ankle_Nm']} of {v[t]['ankle_asked']};" for t in v if "min" in t])
    for k,v in o["band"].items(): print("band",k,{a:v[a] for a in v if a!="what_moves_it"},v["what_moves_it"])
    for k,v in o["stairs_by_weight"]["rows"].items(): print("flight",k,{j:(v[j]["asked_Nm"],v[j]["Nm_at"],v[j]["limit_at_the_end"]) for j in v})
    for r in o["assumed_numbers"]["rows"]: print("assumed",r["most_kg"],"kg |",r["number"],r["range"],r["unit"],r["kg_more_or_less_at_the_two_ends"])
    print("old question",o["old_question"])
    for k,v in o["judged"].items(): print("judged",k,v)
def check():
    o=R_("full"); close(); HOT[0]=o["guard_warmest_over_mean"]["used"]; a=middle(1.51)[1]; b=o["weight_to_write"]["1.51"]["all_at_middle"]; worst=max(abs((v["ratio"]-float(np.interp(v["guard_mean"]-30,*HOT[0])))*(v["guard_mean"]-30)) for v in o["guard_solved_again_at_the_weights_found"].values())
    r=[(o["made_from"]==leg.fingerprint(),"full.json is from the solids as they are now"),(o["air"]["meshes"]==ME,"and from the air as it is now"),(abs(a["kg"]-b["kg"])<=1,f"all at the middle, 1.51 Nm/kg: {a['kg']} kg as stored"),(all(v["highest_within_the_claim_C"]<=60 for v in o["guard_at_the_written_weights"].values()),"guard 60 C or under at the written weights, level and five minutes of stairs: "+str([v["highest_within_the_claim_C"] for v in o["guard_at_the_written_weights"].values()])),(worst<3,f"guard's warmest place by ratio and solved: {worst:.1f} C apart at the weights found")]; [print("ok  " if k else "FAIL",x) for k,x in r]; print("note: the air in it is provisional") if o["provisional"] else None; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    if "--halves" in sys.argv: o=halves(); json.dump(o,open(HERE+"/full_halves.json","w"),indent=1,default=float); [print(k,v) for k,v in o["rows"].items()]; sys.exit()
    if "--table" in sys.argv:
        close(); f=mp.get_context("fork")
        with f.Pool(int(os.environ.get("FARM_CPUS",4))) as X: q=dict(X.map(spot,[(k,p) for p in(1.2,1.51) for k in(50,60,70,80,90)],1)); HOT[0]=ratio(q)
        with f.Pool(int(os.environ.get("FARM_CPUS",4))) as X: o=table(X)
        json.dump(o,open(sys.argv[-1],"w"),indent=1,default=float); [print(r["most_kg"],r["number"],r["range"],r["unit"],r["kg_more_or_less_at_the_two_ends"],r["first_limit_then"]) for r in o["rows"]]; sys.exit()
    q="--quick" in sys.argv; o=main(q); show(o)
    json.dump(o,open(HERE+"/full.json" if not q else sys.argv[-1] if sys.argv[-1]!="--quick" else os.devnull,"w"),indent=1,default=float)
