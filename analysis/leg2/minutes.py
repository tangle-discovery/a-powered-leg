"""I weigh so much: how long can I walk? Minutes until the leg first passes a limit, by weight, room and clothes, and how long a rest gives half of it back.
python minutes.py            minutes.json, some ten minutes (FARM_CPUS sets the processes)
python minutes.py --check    one cell again
Unbroken level walking at 1.25 m/s after an hour of standing with the fans on, 1.2 and 1.51 Nm/kg at the ankle, fans at full speed. Limits as in carries.py: winding 120 C, boards by the maker's rule, guard 60 C (a hand up to a minute), shells 53, cell beside the knee motor 60. "middle": every assumed number at 1, fans, filter and ducts at the middle of their bounds. "95 of 100": the time that 95 of 100 draws of all assumed numbers reach. Rest: standing, fans on, until a second walk lasts half as long as the first. Day: heat.DAY, a carpenter's 8.5 hours, made up by us from published totals. The battery ends the walk too, whichever comes first: full at the first step, down to 10 %; cells hold 0.8 (old) to 1 (new) of their printed 2.6 Ah, 0.9 in the middle (assumed). Computed, nothing built."""
import sys,json,os
import multiprocessing as mp,numpy as np
import leg,drive as D,heat as H,evening as V,winback as W,carries as B
from leg import HERE
KG=(60,70,80,90,100); N=60; MANY=160; CAP=(.8,1.); MID=B.MID; DT=30.                       # MANY draws for trousers at 30 C
SB=json.load(open(HERE+"/standby.json")); W_=dict(electronics=D.A["P_board"],brake_walking=H.BRAKE["W"]/.9,stage_idle_each=1.45*D.stage()["P_idle"],fans_full=4.08/.9,standing=SB["total_W"][SB["states"].index("standing")])          # watts out of the pack; standing: boards' owner's list, standby.py, fans off; converter 0.9: assumed; stage idle is inside the stage losses
STAGE_X=1.45                                                                             # stage losses over the sheet sum, as the boards' owner rates them
COLD=.906                                                                                # what a cell gives at 0 C over 23 C at 2.6 A: read off the maker's drawing, page 1, last points of the curves
PUBLISHED=[dict(what="Vanderbilt knee and ankle, walking 5.1 km/h, wearer 75 kg",W=66.,kind="measured",wh=118.,strides=4500,source="https://pmc.ncbi.nlm.nih.gov/articles/PMC2801882/"),dict(what="the same, standing",W=10.,kind="measured",source="https://pmc.ncbi.nlm.nih.gov/articles/PMC2801882/"),dict(what="Open Source Leg, knee, ankle and electronics, walking",W=9.3+11.2+1.5,kind="measured",wh=34.2,strides=8750,source="https://pmc.ncbi.nlm.nih.gov/articles/PMC7581510/",note="their 2.8 h from 34.2 Wh would need 12 W, not the 22 W they add up to"),dict(what="Michigan knee and ankle, 1.1 m/s, J a stride net of what flows back",J=21.8-7.4,kind="measured",source="https://pmc.ncbi.nlm.nih.gov/articles/PMC7720653/",note="ankle gave 7.7 J a stride forward")]
LONG=.9; DAYS=[round(p*LONG,3) for p in D.PUSH]                                            # "long day": a tenth less push at the ankle, the wearer's own choice
def case(p): c=V.CASES["level_1.25"]; return dict(c,mankle=np.asarray(c["mankle"])*p/D.PUSH[0],soft=True) if p<D.PUSH[0]*.89 else dict(c,mankle=np.asarray(c["mankle"])*p/D.PUSH[0]) if p<D.PUSH[0] else c
def draw(c,kg,charge,back=True):
    """mean current out of the pack while walking, all losses in; back=False: nothing flows back into the pack. And joules a stride: out, back into the pack, and what the knee sends out of its own board"""
    z=D.run(c,kg,charge,90.,90.,V.STAR); k,a=(z[j]["Pe"]+(STAGE_X-1)*z[j]["Pst"] for j in("knee","ankle")); P=k+a+W_["electronics"]+W_["brake_walking"]+W_["fans_full"]; I=np.where(P>0,P,P if back else 0.)/z["V"]; T=z["T"]; return D.mean(I),dict(out=D.mean(np.maximum(P,0))*T,back=-D.mean(np.minimum(P,0))*T,from_knee=-D.mean(np.minimum(k,0))*T,stride_s=T)
def battery(c,kg,cap,back=True,fans=0.):
    """minutes of walking a full pack gives down to 10 %; packs the day of heat.DAY takes (fans: share of full speed's watts while standing), plain and with half an hour of charging at noon at the cells' standard 2.6 A"""
    Q=(10.,30.,60.,100.); I=[draw(c,kg,q,back)[0] for q in Q]; q=np.linspace(10,100,91); y=1/np.interp(q,Q,I); C0=D.CELL["capacity_mAh"]/1000; m=60*C0*cap*float(((y[1:]+y[:-1])/2).sum())/100
    up=dict(D.cases()["stair_up"]); up=D.soft(up) if c.get("soft") else up; still=(W_["standing"]+fans*W_["fans_full"])/36.; w=115.75*.9*C0*cap*60/m/60; s=2*draw(up,kg,60.,back)[0]/60; st=390*still/60; u=w+s+st; use=.9*C0*cap          # 47 walks of 2.25 min and one of 10, eight flights of 15 s, 390 min of standing
    return dict(min=m,packs=u/use,packs_with_noon_charge=(u-min(.5*2.6,u/2))/use,day_Ah=dict(walking=round(w,2),stairs=round(s,2),standing=round(st,2)))
def until(T,o,c,kg,most,note=None):
    """minutes until the first limit, which, and the lumps then"""
    C=np.array([H.shape()["C"][n] for n in H.NODE]); T=np.array(T,float); z=D.run(c,kg,60,90.,90.,V.STAR); I={j:float(np.abs(z[j]["I"]).max()) for j in z if j in("knee","ankle")}; lim={j:H.board_C_for(I[j]) for j in I}; P={j:D.mean(z[j]["Pst"]) for j in I}; old=None
    for k in range(int(most*60/DT)+1):
        if k%4==0: G=H.ours(T,1.25); Am,b=H.matrix(G); q=H.quick(c,kg,T); S=np.linalg.inv(np.diag(C/DT)+Am); face=H.ours.guard_C
        l=dict(winding=max(T[0],T[2])-H.LIM,board=max(W.reads(o,j,P[j],T)-lim[j] for j in P),guard=face-60.,pack=H.near_cell(T)-H.PACK_MAY,shells=B.shells(T),**B.own_rule(z)); w=max(l,key=l.get)
        if l[w]>=0: return k*DT/60,w,T
        T=S@(C/DT*T+b+q)
    return float(most),None,T
def rest(T,o,c,kg,first):
    """minutes of standing until a walk of half the first length is possible again"""
    if first<=1: return None
    t=0.
    for step in(2,3,5,5,5,10,10,20,30,30,60,60):
        T,_=H.stand(T,step); t+=step
        if until(T,o,c,kg,first/2+1)[0]>=first/2: return t
    return None
def one(a):
    kg,room,cloth,p,x,full=a; c=case(p); assert not any(H.EXTRA.values()),"extra heat of another trial is still on"
    with B.moved(x):
        o=B.opt(B.ARR[B.BEST],x)
        with W.at(o,room,cloth):
            T,_=H.stand(np.full(H.NL,float(room)),60); b=battery(c,kg,x.get("cap",.9)); m,w,Te=until(T,o,c,kg,b["min"]); r=dict(min=m,bites=w or "battery",battery=b,extra_heat_W=dict(H.EXTRA))
            if full and w: r["rest_min"]=rest(Te,o,c,kg,m)
            if full or p<=D.PUSH[1]: l,_=B.over(H.day(c,kg),o,c,kg,1.25); r.update(day=bool(max(l.values())<=0),day_bites=max(l,key=l.get),day_over_K=round(float(max(l.values())),1))
            return r
nm=lambda kg,room,cloth,p:f"{kg} kg, room {room}, {'trousers' if cloth else 'shorts'}, {p} Nm/kg"
def floor5(m): return int(m//5*5) if m>=5 else int(m)
def alone(kg,p):
    """the battery without the heat: new, middle, old, old at 0 C; with and without what flows back; watts and joules"""
    c=case(p)
    with B.moved(MID):
        f={n:round(battery(c,kg,q)["min"]) for n,q in(("new",1.),("middle",.9),("old",.8),("old at 0 C",.8*COLD))}; I,J=draw(c,kg,60.); b=battery(c,kg,.9); o=battery(c,kg,.8); u=battery(c,kg,.9,fans=1.); n=battery(c,kg,.9,False)
        return dict(min=f,min_if_nothing_flowed_back=round(n["min"]),J_a_stride={k:round(float(v),1) for k,v in J.items() if k!="stride_s"},W=round(float((J["out"]-J["back"])/J["stride_s"]),1),A_at_60=round(float(I),2),A_at_60_nothing_back=round(float(draw(c,kg,60.,False)[0]),2),day_Ah=b["day_Ah"],packs_a_day={k:[round(v["packs"],2),round(v["packs_with_noon_charge"],2)] for k,v in(("middle",b),("old",o),("middle, fans at full all day",u))})
def against():
    """ours beside published powered legs, worst first: not the same gait nor the same push-off, so a place among them, no test of the model"""
    q=[]
    with B.moved(MID):
        J=draw(case(1.2),75,60.)[1]; w=(J["out"]-J["back"])/J["stride_s"]; bare=w-W_["fans_full"]-W_["brake_walking"]; st=W_["standing"]
        for d in PUBLISHED: v=st if "standing" in d["what"] else bare*J["stride_s"]-W_["electronics"]*J["stride_s"] if "J" in d else w; y=d.get("W",d.get("J")); q.append(dict(d,ours=round(float(v),1),ours_over_theirs_pct=round(100*(float(v)/y-1))))
    return sorted(q,key=lambda d:-abs(d["ours_over_theirs_pct"]))
def main():
    H.shape(); g=np.random.default_rng(7); XS={n:[dict(x,cap=float(c)) for x,c in zip(B.draws(n),CAP[0]+(CAP[1]-CAP[0])*(g.permutation(n)+g.random(n))/n)] for n in(N,MANY)}; K=[(kg,r,c,p) for kg in KG for r in(20,30) for c in(True,False) for p in D.PUSH]+[(kg,30,True,p) for kg in KG for p in DAYS]; n_=lambda k:MANY if k[1]==30 and k[2] else N; J=[(*k,MID,True) for k in K]+[(*k,x,False) for k in K for x in XS[n_(k)]]; o=dict(made_from=leg.fingerprint(),kind="computed",extra_heat_W=dict(H.EXTRA),watts_assumed=W_,battery_alone={f"{kg} kg, {p} Nm/kg":alone(kg,p) for kg in KG for p in D.PUSH},against_published=against(),cells={})
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",3))) as P: R=P.map(one,J,chunksize=2)
    assert not any(any(v["extra_heat_W"].values()) for v in R); a=len(K)
    for i,k in enumerate(K):
        d=R[a:a+n_(k)]; a+=n_(k); t=np.array([v["min"] for v in d]); b=[v["bites"] for v in d]; f=float(np.percentile(t,5)); o["cells"][nm(*k)]=dict(middle=R[i],draws=len(d),min_95_of_100=round(f,1),sure_between=B.sure(t),min_half=round(float(np.median(t))),to_print=[floor5(R[i]["min"]),floor5(f)],first={n:b.count(n) for n in sorted(set(b))},day_done_with_one_spare_in=[round(float(np.mean([v["battery"][y]<=2 for v in d])),2) for y in("packs","packs_with_noon_charge")],packs_a_day_95_of_100=round(float(np.percentile([v["battery"]["packs"] for v in d],95)),2),**(dict(day_heat_holds_in=round(float(np.mean([v["day"] for v in d])),2)) if "day" in d[0] else {}))
    return o
def check():
    F=json.load(open(HERE+"/minutes.json")); k=(80,30,True,D.PUSH[1]); a=one((*k,MID,False)); s=F["cells"][nm(*k)]["middle"]; bad=[]
    for ok,x in((F["made_from"]==leg.fingerprint(),"minutes.json is from the solids as they are now"),(abs(a["min"]-s["min"])<=1,f"80 kg, trousers, 30 C: {a['min']:.0f} min as stored")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
def say(o):
    for k,v in o["battery_alone"].items(): print(k,v)
    for v in o["against_published"]: print(v)
    for k,v in o["cells"].items(): m=v["middle"]; print(f"{k:44s} middle {m['min']:.0f} min ({m['bites']}; battery {m['battery']['min']:.0f}), rest {m.get('rest_min')} | 95 of 100: {v['min_95_of_100']} {v['sure_between']}, half {v['min_half']}, first {v['first']} | print {v['to_print']} | day: heat {'holds' if m['day'] else m['day_bites']}, in {v.get('day_heat_holds_in')}; packs {m['battery']['packs']:.2f}, {v['packs_a_day_95_of_100']}, one spare enough in {v['day_done_with_one_spare_in']}")
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/minutes.json","w"),indent=1,default=float); say(o)
