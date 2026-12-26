"""Sitting down after a walk, a hand or the other calf resting on the leg's guard: how warm is the guard, how long until it is cool enough to rest on, and how warm does the skin get meanwhile?
python sit.py            sit.json, a minute
python sit.py --check    one case again
An hour level at 1.25 m/s, 1.2 Nm/kg, room 30 C, middle case, fans at full while walking; then sitting (the heat sum's standing: boards and idle stages only), fans at full or off. Guard: carbon laminate 1.85 mm, painted. Limits second hand, touch.py: plastic 60 C under a minute (carbon is not named), 44 from a minute on (ISO 13732-1 as quoted); 48 for 1 to 10 minutes, 43 beyond (IEC 60601-1 as quoted).
Skin: touch.py's slab without blood flow, which errs to the hot side. Behind the guard: the gap's air and the frame's rays, as in heat.py. Cloth pressed between: 0.02 m2K/W a layer, assumed; two layers for a calf in trousers on a leg in trousers. The contact is taken to hold the guard's place no cooler than the uncovered guard's back side: the back side cools as the leg does. Computed, nothing built."""
import sys,json
import numpy as np
import leg,drive as D,evening as V,heat as H,winback as W,carries as B,minutes as Q,touch as U
from leg import HERE
LONG=dict(ISO_a_minute_or_longer=44.,IEC_1_to_10_min=48.,IEC_10_min_or_longer=43.); STEP=30.
def cool(kg,cloth,fans,most=90):
    """guard and what stands behind it, every half minute from sitting down"""
    a=B.ARR[B.BEST]; o=B.opt(a)
    with B.moved(B.MID):
        with W.at(o,30,cloth): T,_=H.stand(np.full(H.NL,30.),60); T=H.walk(Q.case(1.2),kg,60,T0=T,dt=30.)[0]; H.ours(T,1.25); walked=float(H.ours.guard_C)
        with W.at(o if fans else B.opt(dict(blow=0,shape={},foil=True)),30,cloth):
            r=[]
            for k in range(int(most*60/STEP)+1):
                H.ours(T,0.); b=H.ours.blown; Tf=float(T[4]); Ta=float(b["into_the_guards_C"]) if b else None; h=float(b["h_gap"]) if b else H.gap_film(H.FLOW["gap"],Tf,float(H.ours.guard_C),True)[1]; ray=4*5.67e-8*((Tf+H.ours.guard_C)/2+273)**3*H._rays(); r.append((float(H.ours.guard_C),h+ray,((h*Ta+ray*Tf)/(h+ray) if b else Tf),Tf)); T,_=H.stand(T,STEP/60,dt=STEP)
    return walked,r
def skin_on(r,layers,start,minutes):
    """skin 0.08 mm deep against the guard from `start` minutes after sitting down"""
    dx=1e-4; dt=1.; n=20; kc,cc=U.M["carbon"]; ks,cs=U.M["skin"]; ns=round(.012/dx); k=np.r_[np.full(n,kc),np.full(ns,ks)]; c=np.r_[np.full(n,cc),np.full(ns,cs)]; k0=int(start*60/STEP); T=np.r_[np.full(n,r[k0][0]),np.linspace(33,37,ns)]; res=dx/2/k[1:]+dx/2/k[:-1]; res[n-1]+=layers*.02; g=1/res; m=c*dx/dt; o=[]
    for i in range(int(minutes*60)):
        h,Tb=r[min(k0+int(i/STEP),len(r)-1)][1:3]; gl=1/(1/h+dx/2/kc); gr=2*ks/dx; d=m.copy(); d[1:]+=g; d[:-1]+=g; d[0]+=gl; d[-1]+=gr; A=np.zeros((3,n+ns)); A[0,1:]=-g; A[1]=d; A[2,:-1]=-g; b=m*T; b[0]+=gl*Tb; b[-1]+=gr*37; T=U.solve_banded((1,1),A,b,check_finite=False); o.append(float(T[n]))
    return o
def one(kg,cloth,fans):
    w,r=cool(kg,cloth,fans); G=np.array([q[0] for q in r]); at=lambda x:next((round(i*STEP/60,1) for i in range(len(G)) if (G[i:]<=x).all()),f"over {round((len(G)-1)*STEP/60)}"); s={}
    for n,l in (("bare skin",0),("one layer of cloth",1),("two layers",2)): t=skin_on(r,l,0,30); s[n]={"1 min":round(t[59],1),"10 min":round(t[599],1),"30 min":round(t[-1],1),"highest":round(max(t),1)}
    return dict(guard_at_the_last_step_C=round(w,1),guard_warmest_while_sitting_C=round(float(G.max()),1),guard_after={f"{m} min":round(float(G[int(m*60/STEP)]),1) for m in(1,5,10,20,30,60)},frame_after_10_min_C=round(r[int(600/STEP)][3]),minutes_until_the_guard_is_under={str(int(x)):at(x) for x in(48.,44.,43.)},skin_C_resting_on_it_from_the_moment_of_sitting=s)
nm=lambda kg,cl,f:f"{kg} kg, {'trousers' if cl else 'shorts'}, fans {'at full' if f else 'off'} while sitting"
def main():
    H.shape(); return dict(made_from=leg.fingerprint(),kind="computed",limits=dict(short=U.ISO,long_C=LONG,IEC=U.IEC),rows={nm(k,c,f):one(k,c,f) for k in(69,80) for c in(True,False) for f in(True,False)})
def check():
    F=json.load(open(HERE+"/sit.json")); H.shape(); a=one(80,True,True); s=F["rows"][nm(80,True,True)]; r=[(F["made_from"]==leg.fingerprint(),"sit.json is from the solids as they are now"),(abs(a["guard_after"]["10 min"]-s["guard_after"]["10 min"])<.5,f"80 kg, guard after 10 minutes {a['guard_after']['10 min']} C as stored")]; [print("ok  " if k else "FAIL",x) for k,x in r]; return [x for k,x in r if not k]
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/sit.json","w"),indent=1,default=float); [print(k,v) for k,v in o["rows"].items()]
