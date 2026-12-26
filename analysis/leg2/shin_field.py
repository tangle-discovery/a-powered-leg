"""Both motor stages on one ribbed aluminium field that sits in a window of the lower front cover, cooled on both faces, held off the frame. Does each board stay below 68 C (full current; the drive stops at 75)?
python analysis/leg2/shin_field.py -> shin_field.json, a minute.   Outer film: analysis/air/film_outside.json, its unlucky side ("less"), rays added; losses x 1.45; star; toes 15.8 deg. Nothing here is built or measured."""
import json,math,sys; sys.dont_write_bytecode=True
import numpy as np
import electric as E,drive as D
from leg import HERE
from stage_choice import loads,LOSS
from stage_ways import FLOOR
F=json.load(open(HERE+"/../air/film_outside.json"))["walking"]["1.25"]["by_surface"]["shin_lower"]
CLOTH=.078                                     # m2K/W, half a clo with the air under it, no wind: as heat.py has it
LEAK=dict(posts=4*.3*20e-6/.006,back=3.)       # W/K of four plastic posts to the frame; W/m2K from the inside air to the field's back through a still gap: assumed
INSIDE=dict(frame=77.,air=60.)                 # C, frame as heat.json at 80 kg; inside air assumed
SPEED=dict(level=1.25,stairs=.5,still=0.)      # m/s of the shin through the air; stairs assumed
PADS=dict(drawn=E.comb("knee")[0],better=1/(.0004/(.9*20e-6)+.00025/(6*22e-6)))        # W/K per transistor through its top: 0.5 mm pad at 3 W/mK with a dry face; 0.25 mm of gap gel at 6 W/mK. The 0.4 mm of moulding at 0.9 W/mK is assumed in both
BACK=dict(drawn=(.0233,.0064),none=(0.,0.))
def film(v,rib,Tw,air,cloth,which="less"):
    """W/K per m2 of outline. Ribs lie across the shin, along the wind: 1.5 thick, 6 apart. Air inside the grooves is counted at 0.6 of the open film (assumed, for the flow helper to solve); rays see the outline only"""
    forced=F[which]*(v/1.25)**.622 if v and not cloth else 0.; free=1.42*(max(Tw-air,.5)/.12)**.25*(.5 if rib else 1.); h=max(forced,free); k=.6 if forced>free else .5
    m=math.sqrt(2*h*k/(150*.0015)); eta=math.tanh(m*rib)/(m*rib) if rib else 1.; q=h*(1+(2*rib/.006*k*eta-(1-k)*.75 if rib else 0.))+4*.88*5.67e-8*((Tw+air)/2+273)**3; return 1/(1/q+CLOTH) if cloth else q
KNEE_SHORT=np.array([0.,.5,0.,.5,0.,.5,0.,0.])   # W in the three low transistors when the knee's windings are shorted in stance: 15 A peak, 40 % of the time, 4.7 mohm; computed in the head of failure()
def failure(L):
    """what the passive leg heats: motor drag as in electric.py battery_dead; line current in star at the knee's stance speed 30 deg/s, 350 motor turns a minute"""
    MO=dict(psi=.030/15,L=35.5e-6,R=.032,p=10); o={}
    for rpm in(100,350,1000,3500): w=rpm*math.pi/30*10; I=MO["psi"]*w/math.hypot(MO["R"],w*MO["L"])/3**.5; o[str(rpm)]=dict(line_A_peak_star=round(I,1),low_transistors_W=round(1.5*I*I*.0047,2),drag_at_knee_Nm=round(1.5*10*MO["psi"]**2*w*MO["R"]/(MO["R"]**2+(w*MO["L"])**2)*70,1))
    return o
def grams(cm2,rib): return cm2*1e-4*(.0025+rib*.25)*2700e3
def run(L,cm2,rib,air,cloth,pads="better",back="drawn",x=LOSS,which="less",still_min=10,fan=0.,push=1.,fail=None,keep=0.,passive=None):
    A=cm2*1e-4; ga1=PADS[pads]; gb=np.array(BACK[back]*3); G,_,ga=E.network(0.); C1=np.array([E.P["cp"]]*6+[E.P["ct"],E.P["cb"]]); Cp=grams(cm2,rib)*.9; R1=.4         # comb's foot on the field: 1 cm2 of greased joint and 10 mm of aluminium, assumed
    gt=np.full(6,ga1); S=gt.sum()+1/R1; B=G-np.diag(G.sum(1)+ga); b=np.zeros(8)
    for a in range(6): B[a,a]-=gt[a]+gb[a]; B[a,:6]+=gt[a]*gt/S; b[a]=gt[a]/R1/S+gb[a]
    def P(cn,j,T): l=L[cn]; return np.r_[np.mean([E.loss(i,l["V"],T[:6]+8.) for i in (l[j][::4]*(push if j=="ankle" else 1.) if cn!="still" else [0.])],axis=0)*x,0,0]
    def boards(cn,Tp):                          # the boards settle in half a minute; steady for the start, stepped afterwards
        o={}
        for j in("ankle","knee"):
            T=np.full(8,Tp+15.)
            for _ in range(12): T=np.linalg.solve(B,-(P(cn,j,T)+ga*INSIDE["air"]+b*Tp))
            o[j]=T
        return o
    inn=LEAK["posts"]+LEAK["back"]*A; qin=LEAK["posts"]*INSIDE["frame"]+LEAK["back"]*A*INSIDE["air"]
    def heat(o,Tp): return sum(float((b*(T-Tp)).sum()) for T in o.values())
    Tp=air+15.
    for _ in range(60): o=boards("level_1.25",Tp); h=film(SPEED["level"],rib,Tp,air,cloth,which)*A+fan; Tp+=.5*((heat(o,Tp)+qin+h*air)/(inn+h)-Tp)
    r=dict(field_g=round(grams(cm2,rib)),W_K_level=round(h,3),stages_W=round(sum(float(P("level_1.25",j,o[j]).sum()) for j in o),1),level=dict(field=round(Tp),**{j:round(float(o[j][6])) for j in o})); tf=FLOOR["strides"]*L["stair_up"]["T"]; dt=.04; k=0; t=0.; top=Tp; first=None
    def go(cn,secs,v,marks):
        nonlocal Tp,k,top,first
        n=int(secs/dt); W={}
        for i in range(n):
            if i%50==0: W={j:P(cn,j,o[j]) for j in o}; h=film(v,rib,Tp,air,cloth,which)*A+fan
            q=heat(o,Tp)+qin-inn*Tp-h*(Tp-air)
            for j in o: o[j]=o[j]+dt*(B@o[j]+b*Tp+ga*INSIDE["air"]+W[j])/C1
            Tp+=dt*q/Cp; top=max(top,Tp)
            if first is None and max(o[j][6] for j in o)>=68: first=i*dt
            if i+1 in marks: r[marks[i+1]]=dict(field=round(Tp),**{j:round(float(o[j][6])) for j in o})
    if fail:                                    # the fan stops; how long until the hotter board reads 68, 71.4 (42 A no longer allowed) and 75 (limp)?
        cn,change=fail; psv=dict(ankle=1.,knee=1.,tau=None,frame=45.,air=40.)|(passive or {}); fan=keep; q0=dict(INSIDE); v=SPEED["stairs" if cn=="stair_up" else "level"]; out=dict(start=r["level"]); t=0.; push_=1.; gone=False
        while t<3600.:
            if int(t/dt+.5)%50==0:
                W={j:(P("still",j,o[j])*psv[j]+(KNEE_SHORT if j=="knee" else 0.) if gone else P(cn,j,o[j])) for j in o}; h=film(v,rib,Tp,air,cloth,which)*A+fan
                if gone and psv["tau"]: e=math.exp(-(t-t0)/60/psv["tau"]); ins={k:psv[k]+(q0[k]-psv[k])*e for k in q0}; qin=LEAK["posts"]*ins["frame"]+LEAK["back"]*A*ins["air"]
                else: ins=q0
            q=heat(o,Tp)+qin-inn*Tp-h*(Tp-air)
            for j in o: o[j]=o[j]+dt*(B@o[j]+b*Tp+ga*ins["air"]+W[j])/C1
            Tp+=dt*q/Cp; t+=dt; hot=max(o[j][6] for j in o)
            for lim in(68.,71.4,75.):
                if hot>=lim and f"minutes_to_{lim:g}" not in out: out[f"minutes_to_{lim:g}"]=round(t/60,1); out[f"first_at_{lim:g}"]=max(o,key=lambda j:o[j][6])
            if change and hot>=68. and not gone: gone=True; t0=t
            if gone: out["passive_hottest"]=round(max(out.get("passive_hottest",0),hot),1)
        out["after_an_hour"]=dict(field=round(Tp),**{j:round(float(o[j][6])) for j in o}); return out
    go("stair_up",10*tf,SPEED["stairs"],{int(3*tf/dt):"floors_3",int(10*tf/dt):"floors_10"}); r["floors_to_68"]=None if first is None else round(first/tf,1)
    if still_min: L["still"]=dict(L["stair_up"]); go("still",60*still_min,0.,{int(60*still_min/dt):"stood_still"})
    r["field_hottest"]=round(top); return r
def main():
    L=loads(80); o=dict(source=E.SRC,kg=80,film="unlucky side",losses_x=LOSS,leak=LEAK,inside_C=INSIDE,pads_W_K=PADS,rows={}); s=lambda q:f"level {q['level']['ankle']}/{q['level']['knee']}  3: {q['floors_3']['ankle']}/{q['floors_3']['knee']}  10: {q['floors_10']['ankle']}/{q['floors_10']['knee']}  field {q['level']['field']}->{q['floors_10']['field']} max {q['field_hottest']}  still {q['stood_still']['ankle']}/{q['stood_still']['knee']}/{q['stood_still']['field']}  68 C after {q['floors_to_68']} floors  {q['field_g']} g  {q['W_K_level']} W/K"
    for cm2 in(86,110):                                                              # 86: what v2/field/shin_field_ribs6.stl has; 110: the whole lower cover, nearly
        for rib in((0.,.006,.009) if cm2==86 else (.006,)):
            for cloth in(False,True):
                for air in(20,30):
                    k=f"{cm2} cm2, ribs {rib*1000:g}, {'trousers' if cloth else 'bare'}, {air} C"; o["rows"][k]=run(L,cm2,rib,air,cloth); print(f"{k:38s}",s(o["rows"][k]),flush=True)
    for nm,q in {"pads as drawn":dict(pads="drawn"),"front face only":dict(back="none"),"losses x 1":dict(x=1.),"film as measured":dict(which="film")}.items(): k=f"86 cm2, ribs 6, bare, 30 C, {nm}"; o["rows"][k]=run(L,86,.006,30,False,**q); print(f"{k:58s}",s(o["rows"][k]),flush=True)
    for nm,q in {"fan 0.2 W/K":dict(fan=.2),"fan 0.4 W/K":dict(fan=.4),"fan 0.6 W/K":dict(fan=.6),"fan stopped, ankle at half current":dict(push=.5),"fan stopped, ankle motor idle":dict(push=0.)}.items(): k=f"86 cm2, ribs 6, trousers, 30 C, {nm}"; o["rows"][k]=run(L,86,.006,30,True,**q); print(f"{k:58s}",s(o["rows"][k]),flush=True)
    o["shorted_knee"]=failure(L); print(o["shorted_knee"]); o["fan_stops"]={}
    for cn in("level_1.25","stair_up"):
        for cloth,air in((True,30),(True,20),(False,30)):
            for passive in(False,True): k=f"{cn}, {'trousers' if cloth else 'bare'}, {air} C, {'passive at 68' if passive else 'walks on'}"; o["fan_stops"][k]=run(L,86,.006,air,cloth,fan=.4,fail=(cn,passive)); print(k,o["fan_stops"][k],flush=True)
    json.dump(o,open(HERE+"/shin_field.json","w"),indent=1)
if __name__=="__main__": main()
