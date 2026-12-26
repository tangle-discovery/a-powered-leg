"""A soft layer on the OUTSIDE of the guard towards the other leg, so that a calf may rest on it: its surface sitting after an hour's walk, the skin on it, what the motors lose, and what the fans' run-on costs.
python softguard.py            softguard.json, two minutes on 4 processes
python softguard.py --check    one case again
As sit.py: an hour level, 1.25 m/s, 1.2 Nm/kg, room 30 C, middle case; then sitting. One of the two guards carries the layer over all but the window (0.39 of its face), which stays bare behind a raised rim. Knit or foamed silicone 0.05 to 0.08 W/mK: assumed, not pressed flat. Both sides get the same air. Outer guard as today. Computed, nothing built."""
import sys,json,multiprocessing as mp
import numpy as np
import leg,drive as D,evening as V,heat as H,winback as W,carries as B,minutes as Q,sit as I,calf_cover as K
from leg import HERE
BARE="bare, as today"; LINE={BARE:0.,**{f"{t} mm, {k} W/mK":t/1000/k for t,k in((1.5,.05),(1.5,.08),(2,.05),(2,.08),(4,.05))}}; SET=dict(R=0.,busy=False); blown_,guard_=H.blown,H.guard; side={}
def behind(h):
    """film the guard sees through the layer, and the layer's surface that goes with a guard's temperature"""
    def To(T):
        t=T
        for _ in range(40): t=(t+H.ROOM+(T-H.ROOM)/(1+SET["R"]*h(t)))/2
        return t
    return (lambda T:1/(1/h(To(T))+SET["R"])),To
def mix(a,b): s=H.FLOW["pane"]; return a+(b-a)*(1-s)/2                                     # half the guards, and of that one all but the window
def blown(Tf,Ts,Q_,h_out,cans=None,n=20):
    SET["busy"]=True
    try: a=blown_(Tf,Ts,Q_,h_out,cans,n); h2,To=behind(h_out); b=blown_(Tf,Ts,Q_,h2,cans,n)
    finally: SET["busy"]=False
    side.update(inner=float(To(b[3])),outer=float(a[3])); return a[0],mix(a[1],b[1]),tuple(mix(x,y) for x,y in zip(a[2],b[2])),a[3],mix(a[4],b[4]),a[5]
def guard(Tf,h_of,b,panes=True):
    if SET["busy"]: return guard_(Tf,h_of,b,panes)
    T,q=guard_(Tf,h_of,b,panes); h2,To=behind(h_of); T2,q2=guard_(Tf,h2,b,panes); side.update(inner=float(To(T2)),outer=float(T)); return T,mix(q,q2)
H.blown,H.guard=blown,guard
FULL,LOW,OFF="fans at full","fans at 1.0 l/s","fans off"
def one(j):
    n,kg,cl,fans=j; K.put(K.C0); SET["R"]=LINE[n]; o=B.opt(B.ARR[B.BEST]); ST=I.STEP
    with B.moved(B.MID):
        with W.at(o,30,cl): T,_=H.stand(np.full(H.NL,30.),60); T=H.walk(Q.case(1.2),kg,60,T0=T,dt=30.)[0]; H.ours(T,1.25); w=dict(side); fr=float(T[4]); cu=float(max(T[0],T[2]))
    with B.moved(B.MID if fans!=LOW else {}):
        with W.at(o if fans!=OFF else B.opt(dict(blow=0,shape={},foil=True)),30,cl):
            r=[];O=[]
            for k in range(int(90*60/ST)+1):
                H.ours(T,0.); b=H.ours.blown; Tf=float(T[4]); f=side["inner"]; Ta=float(b["into_the_guards_C"]) if b else None; h=float(b["h_gap"]) if b else H.gap_film(H.FLOW["gap"],Tf,f,True)[1]; ray=4*5.67e-8*((Tf+f)/2+273)**3*H._rays(); u=1/(1/(h+ray)+SET["R"]); r.append((f,u,((h*Ta+ray*Tf)/(h+ray) if b else Tf),Tf)); O.append(side["outer"]); T,_=H.stand(T,ST/60,dt=ST)
    G=np.array([x[0] for x in r]); O=np.array(O); at=lambda G,x:next((i*ST/60 for i in range(len(G)) if (G[i:]<=x).all()),None); sk=lambda l:(lambda s:{"10 min":round(s[599],1),"30 min":round(s[-1],1),"highest":round(max(s),1)})(I.skin_on(r,l,0,30))
    return j,dict(last_step=dict(layer_C=round(w["inner"],1),bare_guard_and_window_C=round(w["outer"],1),frame_C=round(fr,1),hotter_winding_C=round(cu,1)),layer_warmest_sitting_C=round(float(G.max()),1),layer_after={f"{m} min":round(float(G[int(m*60/ST)]),1) for m in(1,5,10,20,30)},minutes_until_layer_under={str(x):at(G,x) for x in(48,44,43)},minutes_until_outer_guard_under_43=at(O,43),skin_C=dict(bare=sk(0),two_layers_of_cloth=sk(2)))
def last(j):
    """layer and bare guard at the last step"""
    n,kg,cl=j; K.put(K.C0); SET["R"]=LINE[n]
    with B.moved(B.MID),W.at(B.opt(B.ARR[B.BEST]),30,cl): T,_=H.stand(np.full(H.NL,30.),60); T=H.walk(Q.case(1.2),kg,60,T0=T,dt=30.)[0]; H.ours(T,1.25); return j,side["inner"]
def kg(j):
    n,p,wall=j; SET["R"]=LINE[n]; K.put(K.CASE["good joint, bright, washers, pins titanium"] if wall else K.C0); q=[]
    for m in(50,60,70,80,90,100):
        l=K.M.row(m,x=B.MID,push=p)[1]
        if wall: l={a:b for a,b in l.items() if a!="shells"}; l["front shells"]=K.ours.shell8-H.MAY["covers"]; l["cover"]=K.ours.cover_C-60.
        q.append((m,l))
    v=[max(l.values()) for _,l in q]; i=next(k for k in range(len(v)) if v[k]>=0); return j,(round(q[i-1][0]-10*v[i-1]/(v[i]-v[i-1]),1),max(q[i][1],key=q[i][1].get))
def fans():
    """W of both fans"""
    o={}
    for n,x in((FULL,B.MID),(LOW,{})):
        with B.moved(x),W.at(B.opt(B.ARR[B.BEST]),30,True): H.ours(np.full(H.NL,45.),0.); o[n]=round(float(H.ours.blown["W"]),2)
    return o
def main():
    H.shape(); H.disc_size("ankle"); H.disc_size("knee"); H.drawn_ways(); r={n:{} for n in LINE}; KG=(40,45,50,55,60,65,70,75,80); L={}
    with mp.get_context("fork").Pool(4) as P:
        a=P.map_async(one,[(n,k,c,f) for n in LINE for k in(69,80) for c in(True,False) for f in(FULL,OFF)]+[(BARE,k,True,LOW) for k in(69,80)],1); b=P.map_async(kg,[(n,p,w) for n in LINE for p in(1.2,1.51) for w in(False,True)],1); c=P.map_async(last,[(n,k,c) for n in LINE for k in KG for c in(True,False)],1)
        for (n,k,cl,f),x in a.get(): r[n][f"{k} kg, {'trousers' if cl else 'shorts'}, {f} while sitting"]=x
        for (n,p,w),x in b.get(): r[n][f"heaviest, {p} Nm/kg, "+("bright calf wall, washers, titanium pins" if w else "leg of today")]=x
        for (n,k,cl),x in c.get(): L.setdefault((n,cl),[]).append(x)
    for (n,cl),v in L.items(): r[n][f"kg up to which the face is under 48 and 44 C at the last step, {'trousers' if cl else 'shorts'}"]=[round(float(np.interp(x,v,KG,left=0,right=99)),1) for x in(48,44)]
    return dict(made_from=leg.fingerprint(),kind="computed",note="0: not even at 40 kg; 99: over 80 kg",the_48_C_at_69_kg_rests_on="4 mm of 0.05 W/mK, assumed and not looked up for a product; not pressed flat; all of the fans' air passing behind the guards; the limit of 48 C (1 to 10 minutes) quoted second hand and for plastic; fans running while sitting",fans_W=fans(),rows=r)
def check():
    F=json.load(open(HERE+"/softguard.json")); S=json.load(open(HERE+"/sit.json")); H.shape(); n="2 mm, 0.05 W/mK"; a=one((n,80,True,FULL))[1]; t="80 kg, trousers, fans at full while sitting"; b=F["rows"][n][t]; c=F["rows"][BARE][t]["layer_after"]["10 min"]; d=S["rows"][I.nm(80,True,True)]["guard_after"]["10 min"]
    r=[(F["made_from"]==leg.fingerprint(),"softguard.json is from the solids as they are now"),(abs(a["last_step"]["layer_C"]-b["last_step"]["layer_C"])<.3,f"layer {a['last_step']['layer_C']} C as stored"),(abs(c-d)<.3,f"without a layer the same as sit.py: {c} and {d} C")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/softguard.json","w"),indent=1); print(o["fans_W"])
    for n,x in o["rows"].items(): print("\n"+n); [print("  ",k,v) for k,v in x.items()]
