"""How warm the frame gets over a working day, in the hour and with dead fans, for whoever sets something into it that minds warmth (the knee bearings' slide resin).
python frame_day.py            frame_day.json, a minute
python frame_day.py --check    one case again
The heat sum knows ONE temperature for both frames together, not the place at the knee bearing. Middle case, 1.2 or 1.51 Nm/kg, trousers, fans at full; the day is heat.DAY (8.5 hours, about 12,000 steps, made up by us). Sun and a parked car: not in the sum. Computed, nothing built."""
import sys,json
import numpy as np
import leg,drive as D,evening as V,heat as H,winback as W,carries as B,minutes as Q
from leg import HERE
def day(c,m):
    """H.day step by step, the frame every 15 s"""
    T=np.full(H.NL,H.ROOM); up=dict(D.cases()["stair_up"]); up=D.soft(up) if c.get("soft") else up; f=[]; C=np.array([H.shape()["C"][x] for x in H.NODE])
    def go(case,t,v,T):
        for k in range(max(1,int(round(t*4)))):
            if k%8==0: A,b=H.matrix(H.ours(T,v)); q=H.quick(case,m,T); S=np.linalg.inv(np.diag(C/15.)+A)
            T=S@(C/15.*T+b+q); f.append(T[4])
        return T
    def rest(t,T):
        for _ in range(int(t*2)): T=H.stand(T,.5,dt=15.)[0]; f.extend([T[4]]*2)
        return T
    for h in range(17):
        if h==8: T=rest(30,T); continue
        for s in range(3):
            T=go(c,10. if h==5 and s==0 else 2.25,1.25,T)
            if s==1 and h%2: T=go(up,.25,.5,T)
            T=rest(7.5,T)
    f=np.array(f); return dict(highest_C=round(float(f.max()),1),hours_above={str(x):round(float((f>x).sum())/240,1) for x in(45,50,55,60)})
def one(kg,room,push):
    o=B.opt(B.ARR[B.BEST]); c=Q.case(push); up=dict(D.cases()["stair_up"]); up=D.soft(up) if push==1.2 else up; r={}
    with B.moved(B.MID):
        with W.at(o,room,True):
            r["day"]=day(c,kg); T=H.walk(c,kg,60,dt=30.)[0]; r["hour_level_C"]=round(float(T[4]),1); X=T.copy()
            for n in range(1,21):
                X=H.walk(up,kg,.5,T0=X,v=.5,dt=15.)[0]
                if max(X[0],X[2])>110: break
            r["then_stairs"]=dict(minutes=n/2,frame_C=round(float(X[4]),1),stopped_by="winding at 110" if n<20 else "ten minutes")
        with W.at(B.opt(dict(blow=0,shape={},foil=True)),room,True):
            X=T.copy()
            for n in range(1,61):
                X=H.walk(c,kg,1,T0=X,dt=15.)[0]
                if max(X[0],X[2])>110: break
            Y=X.copy(); f=[X[4]]
            for _ in range(90): Y=H.stand(Y,1)[0]; f.append(Y[4])
            r["fans_dead_after_that_hour"]=dict(walks_on_minutes=n,frame_C=round(float(max(f)),1),minutes_above_60_after_stopping=int(sum(x>60 for x in f)),minutes_above_55_after_stopping=int(sum(x>55 for x in f)))
    return r
J=[(60,20,1.2),(70,20,1.2),(80,20,1.2),(80,20,1.51),(60,30,1.2),(70,30,1.2),(80,30,1.2)]; nm=lambda k,r,p:f"{k} kg, room {r} C, {p} Nm/kg"
def check():
    F=json.load(open(HERE+"/frame_day.json")); H.shape(); n=J[1]; a=one(*n)["day"]["highest_C"]; b=F["rows"][nm(*n)]["day"]["highest_C"]; r=[(F["made_from"]==leg.fingerprint(),"frame_day.json is from the solids as they are now"),(abs(a-b)<.3,f"day's highest frame {a} C as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    H.shape(); o=dict(made_from=leg.fingerprint(),kind="computed",place="mean of both frames, not the bearing seat",rows={nm(*j):one(*j) for j in J}); json.dump(o,open(HERE+"/frame_day.json","w"),indent=1); [print(k,v) for k,v in o["rows"].items()]
