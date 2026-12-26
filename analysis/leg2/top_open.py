"""WITHDRAWN 25 December: flow too low in narrow ways, do not quote (analysis/air/check.json, narrow_slot).
The opening at the knee's top open or shut: what the leg bears with the air helper's solved shares.
python top_open.py            top_open.json, a minute on 4 processes
python top_open.py --check    one case again
Frame sum of frame_metal.py (7075 as now, new trunnions, middle), an hour level, 1.25 m/s, room 30 C, trousers. From the duct runs on drawing 3740dbd, ONE mesh of 0.7 mm: total flow and share behind the guards (mean of unlucky and quoted fans), air into the guards, heat off the ankle can. The knee can is not solved: once as in today's sum, once with no fan air at all. Solids 6a0df59. Both guards share the air evenly here; solved, the right one gets less. Computed, nothing built."""
import sys,json,multiprocessing as mp
import leg,heat as H,frame_metal as F
from leg import HERE
B=F.B; M=F.M
RUN=dict(open=dict(total=1.06,share=.15,enter=.575,G=.11,s=.1),shut=dict(total=.96,share=.90,enter=.65,G=.29,s=.4)); NOW={}; b_=H.blown
def blown(Tf,Ts,Q,h,cans=None,n=20):
    if not NOW: return b_(Tf,Ts,Q,h,cans,n)
    F0=dict(H.FLOW); R=H.ROOM; warm=H.warm_in()
    try:
        H.FLOW.update(flow_x=NOW["total"]*(1-NOW.get("past_plate",0.))/Q,knee_air=NOW["knee"]*F0["knee_air"]); a=b_(Tf,Ts,Q,h,cans,n)
        H.FLOW.update(flow_x=NOW["total"]*NOW["share"]/Q,open_back=True,full=False,fan_W=0.,inlet_K=F0["inlet_K"]+NOW["enter"]*(1-NOW.get("past_plate",0.))*max(Ts-R-warm,0)+.13*max(cans[0]-R-warm,0)); b=b_(Tf,Ts,Q,h,cans,n)
    finally: H.FLOW.clear(); H.FLOW.update(F0)
    can=NOW["G"]*((cans[0]-R-warm)-NOW["s"]*(Ts-R-warm)); return a[0],b[1],(can,a[2][1],a[2][2]),b[3],a[4],dict(a[5],h_gap=b[5]["h_gap"],into_the_guards_C=b[5]["into_the_guards_C"] if "into_the_guards_C" in b[5] else None)
H.blown=blown
def one(j):
    n,knee,inlet,p=j; NOW.clear(); NOW.update(RUN[n],knee=knee) if n!="as in today's sum" else None; F.put("7075 as now","new, middle"); x=dict(B.MID,**({"inlet_x":inlet} if inlet!=1 else {})); q=[]; o={}
    way={("ankle_housing","inside_air"):(0.,0.)} if NOW else {}
    for m in(40,50,60,69,80,90):
        r,l=M.row(m,x=x,push=p,way=way); l={a:b for a,b in l.items() if a!="shells"}; l["front shells"]=F.K.ours.shell8-H.MAY["covers"]; l["cover"]=F.K.ours.cover_C-60.; mean=dict(l); ra=(r["guard"]-30)/max(r["frame"]-30,1); hot=30+ra*(float(max(F.ours.near))-30); l["guard over the hot spot"]=hot-60; q.append((m,l,mean))
        if m in(69,80): o[m]=dict(F.TW[0],plate=round(F.ours.plate,1),frame_mean=r["frame"],guard_mean=r["guard"],guard_over_the_trunnions=round(hot,1),cans_W=r["cans_W"],frame_W=r["frame_W"])
    return j,dict(at=o,heaviest=B.heaviest([(m,l) for m,l,_ in q]),heaviest_by_mean_guard=B.heaviest([(m,l) for m,_,l in q]))
nm=lambda n,k,i,p:f"{n}{'' if n.startswith('as') else ', knee can as today' if k else ', knee can without air'}{', inlet 10 K over the room' if i!=1 else ''}, {p} Nm/kg"
JOBS=[(n,k,i,p) for p in(1.2,1.51) for n,k,i in(("as in today's sum",1.,1),("open",1.,1),("open",0.,1),("open",0.,2.),("shut",1.,1),("shut",0.,1))]
def main():
    F.ready()
    with mp.get_context("fork").Pool(4) as P: r={nm(*j):x for j,x in P.imap(one,JOBS)}
    return dict(withdrawn="flow too low in narrow ways, do not quote: total and shares come from the card on one mesh of 0.7 mm (analysis/air/check.json, narrow_slot)",made_from=leg.fingerprint(),kind="computed",provisional="one mesh, knee can not solved",from_the_duct_runs=RUN,rows=r)
def check():
    X=json.load(open(HERE+"/top_open.json")); F.ready(); j=JOBS[4]; a=one(j)[1]["heaviest"]["kg"]; b=X["rows"][nm(*j)]["heaviest"]["kg"]; r=[(X["made_from"]==leg.fingerprint(),"top_open.json is from the solids as they are now"),(abs(a-b)<=1,f"{nm(*j)}: {a} kg as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/top_open.json","w"),indent=1,default=float)
    for n,x in o["rows"].items(): print(n,x["heaviest"],x["heaviest_by_mean_guard"]); [print("    ",m,y) for m,y in x["at"].items()]
