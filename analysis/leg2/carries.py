"""One small blower for the leg, all its air in one line: in high at the front, past the drive stages' ribbed block, the cans and the frames' inner faces, then behind the guards from the top down, out at the heel. What does it carry, and what when the blower is dead?
python carries.py            carries.json (meant for the farm; FARM_CPUS sets the processes)
python carries.py --check    the stored file; the heat the air carries away adds up
Losses of the stages times 1.45, as the boards' owner rates them. Limits: winding 120 C; boards by the maker's rule, margin 7, stop at 75; guard 60 C for a minute, 44 beyond; the stages' block stands inside, out of reach; under trousers the air comes in 5 K warmer than the room; shells 53. Evening stairs: 10 % charge, after the hour.
Which real blower gives which flow: blower.py (boards' owner); 1.0 l/s is what two of 40 x 40 x 15 give through this way with a reserve for dust: onelayout.py. Computed, nothing built.
Decided 24 December 2026, 13:13 UTC, while these draws were running: the MAIN number draws every assumed factor flat in its logarithm, because the uncertainty is a factor; the one with the speed rubbing drawn flat in the factor itself is printed beside it, always. The flow is drawn by its causes (fan, filter, ducts), both fans at full speed."""
import sys,json,os
import multiprocessing as mp,numpy as np
import motor as M_,leg,onefan as N1,drive as D,heat as H,evening as V,winback as W
from leg import HERE
KG=(40,50,60,70,80,90,100,110,120); N=100; MANY=160; MID=dict(fan_x=.7**.5,filter_x=2.,duct_x=1.2**.5,rear_cm2=1.6)       # MID: fans at full speed, the causes of the flow at the middle of their bounds, all else 1.  N, MANY: draws; MANY for the row the page quotes: chosen way, 30 C
SHAPE={"one line":W._S}
ARR={**{f"{s}, {q} l/s":dict(blow=q,shape=w) for s,w in SHAPE.items() for q in(1.0,1.3)},"blower dead":dict(blow=0,shape={},foil=True),"no blower, no guard":dict(blow=None,shape={})}; BEST="one line, 1.0 l/s"; MORE="one line, 1.3 l/s"
SPREAD=dict(film_x=(.7,1.4),field_x=(.5,1.5),fan_x=(.7,1.),filter_x=(1.,4.),duct_x=(.8,1.5),rear_cm2=(1.5,1.6),inner_h=(.5,1.7),stage_losses=(1./1.45,1.),board_K_W=(.8,1.4),drag_still=(.75,1.25),drag_speed=(.6,3.),needle=(.7,2.),screw_mu=(.8,1.6),winding_to_can=(.7,1.5),can_to_frame=(.6,1.4),cloth=(.6,1.6),film=(.75,1.4),inner_air=(.7,1.4),brake_W=(.75,2.25),emissivity=(.85,1.1),inlet_x=(.6,2.),foil_x=(.5,1.5))      # bounds of every assumed number, times its value: our judgement. drag_still: one knee with this motor size measured 1.1 Nm by hand, ours says 1.2; drag_speed: open upward, because the same knee won nothing back in swing where our sum wins 2 to 3 J (winback.json, drag)
[ARR[k].update(foil=True) for k in(BEST,MORE)]
def opt(a,x=None): x=x or {}; return W.opt(dict(foil=a.get("foil",False),field=True,blow=a["blow"],shape=a["shape"],loss=1.45*x.get("stage_losses",1.),comb=x.get("board_K_W",1.)))
def spread_ours(x):
    """our conductances with every assumed one moved by the draw x"""
    _o=H.ours
    def f(T,v=0.,trousers=None):
        G=_o(T,v,trousers)
        for a,b in list(G):
            k=x["film"] if b=="room" and a in(("covers","calf_shell") if H.ENV["blow"] is not None else ("frame","covers","calf_shell")) else 1/x["winding_to_can"] if a.endswith("_winding") else x["can_to_frame"] if a.endswith("housing") and b=="frame" else x["inner_air"] if b=="inside_air" else 1.
            G[a,b]*=k
        return G
    return f
class moved:
    """every assumed number moved by the draw x, and back again"""
    def __init__(s,x): s.x={**{k:1. for k in SPREAD},**(x or {})}; s.causes="fan_x" in (x or {})                 # flow over the way's 1.0 l/s: from the causes, fans at full speed, where they are drawn
    def __enter__(s):
        x=s.x; x["flow_x"]=N1.net(x["fan_x"],x["filter_x"],x["duct_x"],x["rear_cm2"] if x["rear_cm2"]>1.2 else 1.6) if s.causes else x.get("flow_x",1.); s.k=dict(D.A),dict(H.EPS),H.BRAKE["W"],dict(H.FLOW),H.ours,H.CLOTH; a=s.k[0]; D.A.update(T_h=a["T_h"]*x["drag_still"],c_e=a["c_e"]*x["drag_speed"],T_pre=a["T_pre"]*x["drag_still"],needle=a["needle"]*x["needle"]); H.BRAKE["W"]*=x["brake_W"]; H.EPS.update({k:min(.97,e*x["emissivity"]) for k,e in s.k[1].items()}); D.eta.__defaults__=(D.SCREW_MU*x["screw_mu"],); H.FLOW.update({k:x[k] for k in("film_x","field_x","flow_x")},full=s.causes,inner_h=s.k[3]["inner_h"]*x["inner_h"],foil_e=s.k[3]["foil_e"]*x["foil_x"]); H.WARM_X=x["inlet_x"]; H.ours=spread_ours(x); H.CLOTH=.078*x["cloth"]; H._Q.clear(); H._S.clear()
    def __exit__(s,*a): D.A.clear(); D.A.update(s.k[0]); H.EPS.update(s.k[1]); H.WARM_X=1.; H.BRAKE["W"]=s.k[2]; H.FLOW.update(s.k[3]); H.ours=s.k[4]; H.CLOTH=s.k[5]; D.eta.__defaults__=(D.SCREW_MU,); H._Q.clear(); H._S.clear()
def own_rule(z):
    """K over the warmest frame sensor that still lets the ankle's push through: the leg's one touch rule, touch_rule.py. Only where the sensor's place is reckoned (full.py)"""
    if not getattr(H,"SENSOR",None): return {}
    a,b=H.FADE_FRAME; return {"own rule":H.SENSOR()-(b-(b-a)*min(1.,float(np.abs(z["ankle"]["I"]).max())/M_.motor(V.STAR)["Ipk"]))}
def shells(T,long=False):
    """front shells and calf, K over what a hand bears; in the closed leg (full.py) the calf is an outer cover, 60 C, over a warm wall nobody touches"""
    c=getattr(H,"COVER",None); return max(T[8],T[9])-(44. if long else 53.) if c is None else max(T[8]-(44. if long else 53.),c()-(44. if long else 60.))
def over(T,o,c,kg,v,long=False):
    """how far each limit is passed [K], and what a hand meets"""
    H.ours(T,v); bare=o["blow"] is None; face=T[4] if bare else H.ours.guard_C; z=D.run(c,kg,60,90.,90.,V.STAR); b=max(W.reads(o,j,D.mean(z[j]["Pst"]),T)-H.board_C_for(float(np.abs(z[j]["I"]).max())) for j in("knee","ankle"))
    return dict(winding=max(T[0],T[2])-H.LIM,board=b,pack=H.near_cell(T)-H.PACK_MAY,guard=face-(44. if long else 51. if bare else 60.),**({} if H.FLOW['closed'] else dict(field=T[6]-(44. if long else 51.))),shells=shells(T,long),**own_rule(z)),face
def walk(kg,a,room,cloth,push,what,x=None,full=False):
    c=V.CASES["level_1.25"]; c=dict(D.soft(c),soft=True) if push==D.PUSH[1] else c; o=opt(a,x)
    with W.at(o,room,cloth):
        T=H.walk(c,kg,60,v=1.25,dt=30.)[0] if what=="hour" else H.day(c,kg); l,face=over(T,o,c,kg,1.25); g,_=over(T,o,c,kg,1.25,True); r=dict(limits=l,long=g)
        if full: B=H.ours.blown; r.update(T={n:round(float(t)) for n,t in zip(H.NODE,T)},touched_C=round(float(face)),**({k:round(B[k],1) for k in("out_C","field_W","frame_W","cans_W","inner_face_W")} if B else {}))
        return r
def heaviest(q):
    """kg at which the first limit is met, straight between the weights, and which; 0: not even the lightest"""
    r=np.array([max(b.values()) for _,b in q]); name=lambda i:max(q[i][1],key=q[i][1].get)
    if r[0]>=0: return dict(kg=0,bites=name(0))
    n=np.nonzero(r>=0)[0]
    if not len(n): return dict(kg=q[-1][0],bites=None)
    i=n[0]; return dict(kg=int(q[i-1][0]+(q[i][0]-q[i-1][0])*-r[i-1]/(r[i]-r[i-1])),bites=name(i))
def one(a):
    kind,key,x=a
    if kind=="walk":
        n,room,cl,p,what=key; q=[(k,walk(k,ARR[n],room,cl,p,what,full=True)) for k in KG]; return kind,key,dict(a_minutes_touch=heaviest([(k,v["limits"]) for k,v in q]),longer_touch=heaviest([(k,v["long"]) for k,v in q]),no_touch_rule=heaviest([(k,{i:v["limits"][i] for i in("winding","board","pack")}) for k,v in q]),at={k:{**v["T"],**{i:v[i] for i in v if i not in("limits","long","T")}} for k,v in q if k in(60,80,100)})
    if kind=="stairs": n,kg,room,cl,p=key; return kind,key,W.climb({**opt(ARR[n]),"push":p},kg,10,room,cl,(.25,1.,3.,10.))
    i,n,room,cl,p=key
    with moved(x): return kind,key,dict(heaviest([(k,walk(k,ARR[n.split(", speed rubbing")[0]],room,cl,p,"hour",x)["limits"]) for k in KG]),x=x)
FLAT=()                                                                              # names drawn flat in the factor; all others flat in its logarithm
def draws(N=N,flat=FLAT):
    g=np.random.default_rng(11); U=(np.array([g.permutation(N) for _ in SPREAD]).T+g.random((N,len(SPREAD))))/N; return [{k:float(a+(b-a)*u if k in flat else a*(b/a)**u) for (k,(a,b)),u in zip(SPREAD.items(),r)} for r in U]
nm=lambda n,room,cl,p:f"{n} | room {room}, {'trousers' if cl else 'shorts'}, {p} Nm/kg"
def sure(kg,p=.05):
    """between which draws the true line that 95 of 100 bear lies, 19 times out of 20: ranks from the binomial, as if the draws were plain random (ours are spread evenly, so this is on the wide side)"""
    from math import comb
    n=len(kg); s=np.sort(kg); F=np.cumsum([comb(n,k)*p**k*(1-p)**(n-k) for k in range(40)]); lo=int(np.searchsorted(F,.025)); hi=int(np.searchsorted(F,.975))+1; return [int(s[max(lo-1,0)]),int(s[min(hi-1,n-1)])]
def main():
    H.shape(); X=draws(); XM=draws(MANY); XF=draws(MANY,("drag_speed",)); J=[("walk",(n,r,c,p,w),None) for w in("day","hour") for n in ARR for r in(20,30) for c in(True,False) for p in D.PUSH]+[("stairs",(n,k,r,True,p),None) for n in ARR for k in(80,100) for r in(20,30) for p in D.PUSH]+[("draw",(i,n,r,True,p),(XM if n==BEST and r==30 else X)[i]) for n in(BEST,) for r in(20,30) for p in D.PUSH for i in range(MANY if n==BEST and r==30 else N)]
    J+=[("draw",(i,BEST+", speed rubbing drawn flat in the factor",30,True,p),XF[i]) for p in D.PUSH for i in range(MANY)]
    o=dict(made_from=leg.fingerprint(),kind="computed",assumed=dict(FLOW=H.FLOW,FIELD=H.FIELD),spread=SPREAD,draws=N,draws_chosen_way_30_C=MANY,air={},hour={},day={},evening_stairs={},band={}); R={}
    for n,a in ARR.items():
        if a["blow"]:
            with W.at(opt(a)): o["air"][n]={k:round(float(v),3) for k,v in H.blower(a["blow"]).items()}
    with mp.get_context("fork").Pool(int(os.environ.get("FARM_CPUS",3))) as p:
        for kind,key,v in p.imap_unordered(one,J,chunksize=1):
            if kind=="walk": o[key[4]][nm(*key[:4])]=v
            elif kind=="stairs": o["evening_stairs"][f"{key[0]} | {key[1]} kg, room {key[2]}, trousers, hour at {key[4]} Nm/kg"]=v
            else: R.setdefault(key[1:],[]).append(v)
    rk=lambda y:np.argsort(np.argsort(y)).astype(float)
    for k,v in R.items():
        kg=np.array([q["kg"] for q in v],float); b=[q["bites"] for q in v]; o["band"][nm(*k)]=dict({f"kg_{a}":int(np.percentile(kg,a)) for a in(5,25,50,75,95)},kg_5_sure_between=sure(kg),carries_80_kg=round(float((kg>=80).mean()),2),bites={str(i):round(b.count(i)/len(b),2) for i in sorted(set(b),key=str)},what_moves_it=dict(sorted({n:round(float(np.corrcoef(rk([q["x"][n] for q in v]),rk(kg))[0,1]),2) for n in SPREAD}.items(),key=lambda t:-abs(t[1]))[:6]) if kg.std() else {})
    for n in("hour","day","evening_stairs","band"): o[n]=dict(sorted(o[n].items()))
    return o
def check():
    F=json.load(open(HERE+"/carries.json")); bad=[]; k=nm(BEST,30,True,1.2); a=walk(80,ARR[BEST],30,True,1.2,"hour",full=True); s=F["hour"][k]["at"]["80"]
    with W.at(opt(ARR[BEST]),30,True): H.FLOW.update(top_cm2=1e-6,cap_cm2=0.); q1,q,inn,_,To,B=H.blown(60.,50.,1.5,lambda x:1e-9,(70.,70.)); gain=B["C"]*(To-H.ROOM-H.warm_in())-q1-B["W"]          # still parts off: they give to the room, not to this air
    with moved({}): m=walk(80,ARR[BEST],30,True,1.2,"hour",full=True)
    for ok,x in((F["made_from"]==leg.fingerprint(),"carries.json is from the solids as they are now"),(abs(a["T"]["frame"]-s["frame"])<=1,f"80 kg, {BEST}: frame {a['T']['frame']} C as stored"),(abs(gain-q-sum(inn))<.05*gain,f"nothing lost outside: the air takes {gain:.2f} W, frame and cans give {q+sum(inn):.2f}"),(m["T"]==a["T"],"a draw with nothing moved changes nothing")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/carries.json","w"),indent=1,default=float)
    for n,b in o["air"].items(): print(n,b)
    for w in("hour","day"):
        for k,v in o[w].items(): print(w,k,"|",v["a_minutes_touch"],v["longer_touch"],v["no_touch_rule"])
    for k,v in o["evening_stairs"].items(): print(k,"|",*[f"{t}: knee {v[t]['knee_Nm']} of {v[t]['asked']} ({v[t]['bites']}), ankle {v[t]['ankle_Nm']} of {v[t]['ankle_asked']};" for t in v if "min" in t])
    for k,v in o["band"].items(): print("band",k,v)
