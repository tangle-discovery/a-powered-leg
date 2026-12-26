"""Two trials for today's leg: what is lost when only a share of the fans' air goes on behind the guards and past the ankle can (the rest leaves at the knee's top), and how long the fans run on after a walk at full and at half speed.
python guard_share.py            guard_share.json, a minute on 4 processes
python guard_share.py --check    one case again
Middle case, room 30 C, trousers unless said. Same air through the boards' plate in all; share 0.19 is the air helper's first coarse duct run, provisional. Half speed: half the air, an eighth of the watts (fan laws). Computed, nothing built."""
import sys,json,leg
import multiprocessing as mp,numpy as np,sit as I,heat as H,carries as B,margins as M,winback as W,minutes as Q
b_=H.blown; S_={"x":1.}
def blown(Tf,Ts,Q_,h,cans=None,n=20):
    a=b_(Tf,Ts,Q_,h,cans,n)
    if S_["x"]==1: return a
    F=dict(H.FLOW); Tin=H.ROOM+H.warm_in(); H.FLOW.update(flow_x=F["flow_x"]*S_["x"],open_back=True,full=False,fan_W=0.,inlet_K=F["inlet_K"]+a[5]["into_the_guards_C"]-Tin)
    try: b=b_(Tf,Ts,Q_,h,cans,n)
    finally: H.FLOW.clear(); H.FLOW.update(F)
    return a[0],b[1],(b[2][0],a[2][1],a[2][2]),b[3],a[4],dict(a[5],h_gap=b[5]["h_gap"])
H.blown=blown
def kg(j):
    x,p,cl=j; S_["x"]=x; q=[(m,M.row(m,x=B.MID,push=p,cloth=cl)[1]) for m in(40,50,60,70,80,90)]; r=M.row(80,x=B.MID,push=p,cloth=cl)[0]; return j,B.heaviest(q),{k:r[k] for k in("winding","frame","guard","field","cans_W","frame_W")}
def half(j):
    kg_,cl,rule=j; S_["x"]=1.; o=B.opt(B.ARR[B.BEST])
    with B.moved(B.MID),W.at(o,30,cl):
        T,_=H.stand(np.full(H.NL,30.),60); T=H.walk(Q.case(1.2),kg_,60,T0=T,dt=30.)[0]; full=H.FLOW["flow_x"]; t=0; s=0
        while t<150:
            slow=rule=="half" or (rule=="half under 56" and T[4]<56); H.FLOW["flow_x"]=full*(.5 if slow else 1); H.ours(T,0.)
            if H.ours.guard_C<=43: break
            T,_=H.stand(T,.5,dt=30.); t+=.5; s+=.5*slow
    return j,dict(minutes=t,at_half=s,Wh=round((t-s)*4.08/60+s*4.08/8/60,2),frame=round(float(T[4]),1))
def decided(j):
    """full speed while the frame's bead is above 56 C, then half, stop at 46 C or after 60 minutes"""
    kg_,cl,x=j; S_["x"]=x; o=B.opt(B.ARR[B.BEST])
    with B.moved(B.MID),W.at(o,30,cl):
        T,_=H.stand(np.full(H.NL,30.),60); T=H.walk(Q.case(1.2),kg_,60,T0=T,dt=30.)[0]; full=H.FLOW["flow_x"]; t=s=0; g43=None
        while True:
            slow=T[4]<=56; H.FLOW["flow_x"]=full*(.5 if slow else 1); H.ours(T,0.); g=float(H.ours.guard_C); g43=t if g43 is None and g<=43 else g43
            if T[4]<=46 or t>=60: break
            T,_=H.stand(T,.5,dt=30.); t+=.5; s+=.5*bool(slow)
    return j,dict(minutes=t,at_half=s,Wh=round((t-s)*4.08/60+s*4.08/8/60,2),bead_at_the_stop_C=round(float(T[4]),1),guard_at_the_stop_C=round(g,1),guard_under_43_after_min=g43)
def ready(): H.shape(); H.disc_size("ankle"); H.disc_size("knee"); H.drawn_ways()
def check():
    F=json.load(open(leg.HERE+"/guard_share.json")); ready(); a=kg((.19,1.2,True))[1]["kg"]; b=F["share_behind_the_guards"]["0.19, 1.2 Nm/kg"]["heaviest"]["kg"]; r=[(F["made_from"]==leg.fingerprint(),"guard_share.json is from the solids as they are now"),(abs(a-b)<=1,f"share 0.19: {a} kg as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    ready(); o=dict(made_from=leg.fingerprint(),kind="computed",share_behind_the_guards={},run_on={})
    with mp.get_context("fork").Pool(4) as P:
        for (k,c,r),x in P.imap(half,[(k,c,r) for k in(69,80) for c in(True,False) for r in("full","half","half under 56")]): o["run_on"][f"{k} kg, {'trousers' if c else 'shorts'}, {r}"]=x
        for (x,p,c),b,t in P.imap(kg,[(x,p,True) for x in(1.,.5,.19) for p in(1.2,1.51)]): o["share_behind_the_guards"][f"{x}, {p} Nm/kg"]=dict(heaviest=b,at_80_kg=t)
        o["run_on_as_decided"]={f"{k} kg, {'trousers' if c else 'shorts'}, share {x}":r for (k,c,x),r in P.imap(decided,[(k,c,x) for k in(69,80) for c in(True,False) for x in(1.,.19)])}
    json.dump(o,open(leg.HERE+"/guard_share.json","w"),indent=1,default=float); [print(k,v) for q in("share_behind_the_guards","run_on","run_on_as_decided") for k,v in o[q].items()]
