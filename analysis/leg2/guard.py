"""A thin plastic guard off the outer faces of the side frames, touched instead of the metal: how warm it gets, how warm the frame, what the pair sheds, and which gap is right.
python guard.py            guard.json and the headline (about a minute)
python guard.py --check    the stored file; no gap and a very wide gap against what they must give
Guard: v2/guard sketch: wall 1.5, black frame behind, open above and below. Air rising in the gap: Elenbaas' rule (textbook, from memory: assumed); wind outside: the air helper's low film; no wind in the gap; plastic emissivity 0.9: assumed. Computed, nothing built."""
import sys,json
import numpy as np
import leg,heat as H,drive as D
from leg import HERE,L
B=H.drawn_ways()["drawn: resin and greased discs"]; OWN={("stage","frame"):(.1,0),("stage","room"):(1,.4)}; GAPS=(.002,.0035,.005,.0065,.008,.010,.015); AREA=H.FILMS["frame"]["area_cm2"]*1e-4
def pair(Tf,room,gap,panes,cloth,v):
    """guard C and watts both frames shed at a frame temperature; gap None: bare"""
    keep=H.ROOM,dict(H.ENV); H.ROOM=float(room); H.ENV.update(cloth=cloth,film="less",guard=(gap,panes) if gap else None); T=np.full(H.NL,40.); T[4]=Tf; H.WHATIF.clear()
    try: G=H.ours(T,v); return (round(float(H.ours.guard_C),1) if gap else None),round(float(G["frame","room"]*(Tf-room)),1)
    finally: H.ROOM=keep[0]; H.ENV.update(keep[1])
def frame_at(limit,*a):
    """frame temperature at which the guard reaches `limit`"""
    lo,hi=a[0],200.
    for _ in range(20): x=(lo+hi)/2; lo,hi=(x,hi) if pair(x,*a)[0]<limit else (lo,x)
    return round(lo,1)
def leg_hour(m,push,room,gap,panes,cloth,own):
    keep=H.ROOM,dict(H.ENV); H.ROOM=float(room); H.ENV.update(cloth=cloth,film="less",guard=(gap,panes) if gap else None); H.WHATIF.clear(); H.WHATIF.update({**B,**(OWN if own else {})}); c=D.cases()["level_1.25"]; c=D.soft(c) if push==D.PUSH[1] else c; f=lambda T,v:(H.ours(T,v),round(float(H.ours.guard_C)) if gap else None)[1]
    try:
        T=H.walk(c,m,60,dt=30.)[0]; g=f(T,1.25); b=max(H.thermistor(j,W,T,own) for j,(W,_) in H.stage_now(c,m).items()); S=H.stand(T,10)[0]; return dict(frame_C=round(float(T[4])),guard_C=g,board_C=round(b),ankle_winding_C=round(float(T[2])),after_10_min_standing=dict(frame_C=round(float(S[4])),guard_C=f(S,0.)))
    finally: H.ROOM=keep[0]; H.ENV.update(keep[1]); H.WHATIF.clear()
def main():
    wide=[2*float(L.env(z)[2]) for z in range(100,495,5)]; o=dict(made_from=leg.fingerprint(),kind="computed",frame_width_mm=round(max(wide),1),gap_that_fits_115_mm=round((115-max(wide))/2-1.5,1),shed={},limits={},hour={})
    for cl in(False,True):
        for v,n in((1.25,"walking"),(0.,"standing")):
            for r in(20,30):
                k=f"{'trousers' if cl else 'shorts'}, {n}, room {r}"; o["shed"][k]={"bare, frame 51 C":pair(51.,r,None,True,cl,v)[1]}
                for p in(False,True):
                    q="panes" if p else "open windows"
                    for g in GAPS: a=(r,g,p,cl,v); o["shed"][k][f"{q}, gap {g*1000:g}"]={f"frame {t}":dict(zip(("guard_C","shed_W"),pair(float(t),*a))) for t in(51,60,75)}; o["limits"].setdefault(k,{})[f"{q}, gap {g*1000:g}"]={f"frame_C_when_guard_{l}":(x:=frame_at(float(l),*a)) for l in(60,44)}|{f"shed_W_when_guard_{l}":pair(frame_at(float(l),*a),*a)[1] for l in(60,44)}
    for m,push in((80,1.51),(80,1.2),(60,1.2)):
        for cl in(False,True):
            for r in(20,30):
                for own in(False,True): o["hour"][f"{m} kg, {push} Nm/kg, {'trousers' if cl else 'shorts'}, room {r}, stages {'on their own plate' if own else 'on the frame'}"]={"bare":leg_hour(m,push,r,None,True,cl,own),"guard, open windows":leg_hour(m,push,r,.0035,False,cl,own),"guard, panes":leg_hour(m,push,r,.0035,True,cl,own),"guard 8 mm, panes":leg_hour(m,push,r,.008,True,cl,own)}
    return o
def check():
    F=json.load(open(HERE+"/guard.json")); bad=[]; a=pair(60.,30,.0035,True,False,1.25); s=F["shed"]["shorts, walking, room 30"]["panes, gap 3.5"]["frame 60"]; t=pair(60.,30,.00005,True,False,1.25); b=pair(60.,30,None,True,False,1.25)
    for ok,x in((F["made_from"]==leg.fingerprint(),"guard.json is from the solids as they are now"),(abs(a[1]-s["shed_W"])<.2 and abs(a[0]-s["guard_C"])<.2,"3.5 mm as stored"),(t[0]>59 and abs(t[1]/b[1]-1)<.12,f"a guard lying on the frame is as warm as the frame ({t[0]} C) and sheds as much ({t[1]} against {b[1]} W, other finish)")): print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/guard.json","w"),indent=1,default=float); print("frame width",o["frame_width_mm"],"mm; gap that keeps the leg at 115:",o["gap_that_fits_115_mm"])
    for k,x in o["limits"].items(): print(k,"| bare at 51 C sheds",o["shed"][k]["bare, frame 51 C"],"W"); [print(f"    {n}: "+", ".join(f"{a.replace('_',' ')} {b}" for a,b in y.items())) for n,y in x.items() if n.split()[-1] in("3.5","5","8","10","15")]
    for k,x in o["hour"].items(): print(k); [print("    ",n,y) for n,y in x.items()]
