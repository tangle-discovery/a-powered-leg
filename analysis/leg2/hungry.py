"""Are our drives hungry, or is our gait asked for more? Published walks of two powered legs put into our drives, our joules beside their measured ones; then what would bring ours down, one change at a time.
python hungry.py            hungry.json, half a minute
python hungry.py --check    the stored file; joint work of the curves against the powers they published
Michigan's leg, able-bodied wearer of 73 kg on a bypass, 0.9 to 1.6 m/s: angles, measured torques, battery power read off figures 16, 17, 18, 19 by colour (michigan_walk.json), https://pmc.ncbi.nlm.nih.gov/articles/PMC7720653/ . The stride's time is not printed: it is the one at which torque times speed of the knee gives their knee power. Their leg draws a quiet 17 to 21 W in early stance, electronics and all: both ways are given.
Open Source Leg: angles and torques of one wearer read off figure 5 by eye, 75 kg and 1.15 s (104 steps a minute) assumed, https://pmc.ncbi.nlm.nih.gov/articles/PMC7581510/ : rough. Computed, nothing built."""
import sys,json
import numpy as np
import leg,drive as D,heat as H,evening as V,minutes as Q
from leg import HERE
mean=D.mean; pos=lambda x:mean(np.maximum(x,0)); IDLE=2*1.45*D.stage()["P_idle"]
def ours(c,kg):
    z=D.run(c,kg,60,60.,60.,V.STAR); T=c["T"]; k={j:dict(copper=mean(z[j]["Pcu"])*T,rubbing=mean(z[j]["Prub"])*T,stage=1.45*mean(z[j]["Pst"])*T,battery=(mean(z[j]["Pe"])+.45*mean(z[j]["Pst"]))*T) for j in("knee","ankle")}
    return dict({f"{j}_{n}_J":round(float(v),1) for j,d in k.items() for n,v in d.items()},net_J=round(float(k["knee"]["battery"]+k["ankle"]["battery"]),1),net_above_idle_J=round(float(k["knee"]["battery"]+k["ankle"]["battery"]-IDLE*T),1),asked_and_given_Nm={j:[V.worst(z,j)["peak_asked_Nm"],V.worst(z,j)["given_there_Nm"]] for j in k})
def michigan():
    o={}
    for v,d in json.load(open(HERE+"/michigan_walk.json")).items():
        d={k:np.array(x) for k,x in d.items()}; w={j:d[j+"_Nm"]*np.radians(D.smooth(d[j+"_deg"])[1]) for j in("knee","ankle")}; T=pos(w["knee"])/pos(d["P_K"]); quiet=float(np.median(d["P_E"][5:35])); n=mean(d["P_E"])*T
        c=dict(T=T,knee=d["knee_deg"],ankle=d["ankle_deg"],mknee=-d["knee_Nm"]/73,mankle=-d["ankle_Nm"]/73); u=ours(c,73); a=n-quiet*T
        o[v+" m/s"]=dict(stride_s=round(float(T),2),joint_work_J={j:[round(float(pos(x)),1),round(float(-pos(-x)),1)] for j,x in w.items()},theirs=dict(net_J=round(float(n),1),above_their_quiet_draw_J=round(float(a),1),quiet_W=round(quiet,1)),ours=u,ours_over_theirs_pct=round(100*(u["net_J"]/n-1)),above_quiet_ours_over_theirs_pct=round(100*(u["net_above_idle_J"]/a-1)),peak_knee_W=round(float(w["knee"].max()/T)))
    return o
EYE=dict(knee_deg=[(0,0),(45,0),(52,8),(60,35),(68,52),(75,38),(84,8),(90,0),(100,0)],knee_Nm_kg=[(0,0),(45,0),(55,-.1),(62,0),(71,.6),(78,0),(84,-.2),(92,-.05),(100,0)],ankle_deg=[(0,0),(8,-11),(20,-3),(42,10),(50,3),(60,-11),(70,1),(100,0)],ankle_Nm_kg=[(0,0),(7,.4),(17,0),(30,-.6),(45,-1.3),(55,-.8),(62,0),(66,.2),(72,0),(100,0)])
def osl(kg=75.,T=120/104):
    g={k:np.interp(np.arange(101),*zip(*v)) for k,v in EYE.items()}; g={k:np.convolve(np.r_[v[-4:-1],v,v[1:4]],np.ones(7)/7,"valid") for k,v in g.items()}; c=dict(T=T,knee=g["knee_deg"],ankle=g["ankle_deg"],mknee=-g["knee_Nm_kg"],mankle=-g["ankle_Nm_kg"]); u=ours(c,kg); w={j:(round(u[j+"_battery_J"]/T,1),t) for j,t in(("knee",9.3),("ankle",11.2))}
    return dict(W_ours_and_theirs=w,ours=u,note="read by eye, weight assumed; their text's 2.8 h from 34.2 Wh would need 12 W in all, not 22")
def saving():
    """one change at a time, 80 kg, 1.2 and 1.51 Nm/kg, fans at full, 0.9 of the cells' charge: minutes a full pack gives, mean watts"""
    A0=dict(D.A); W0=dict(Q.W_); S0=D.stage; B0={j:dict(v) for j,v in D.BASE.items()}; o={}
    def go(name,why,A=None,W=None,push=None,G=None,fit=1.45):
        r=[]
        try:
            D.A.update(A or {}); Q.W_.update(W or {}); Q.STAGE_X=fit
            for j,g in(G or {}).items(): D.BASE[j].update(g)
            for p in D.PUSH[::-1]: c=V.CASES["level_1.25"]; c=dict(c,mankle=np.asarray(c["mankle"])*(push or 1.)*p/D.PUSH[0]); J=Q.draw(c,80,60.)[1]; r.append((Q.battery(c,80,.9)["min"],(J["out"]-J["back"])/J["stride_s"]))
        finally: D.A.clear(); D.A.update(A0); Q.W_.clear(); Q.W_.update(W0); Q.STAGE_X=1.45; [D.BASE[j].clear() or D.BASE[j].update(v) for j,v in B0.items()]
        b=o.get("as it is"); o[name]=dict(minutes=[round(x[0]) for x in r],W=[round(float(x[1]),1) for x in r],**({} if b is None else dict(more_minutes_pct=[round(100*(x[0]/y-1)) for x,y in zip(r,b["_m"])])),why=why,_m=[x[0] for x in r])
    a=A0; go("as it is","")
    go("push-off a tenth smaller","the wearer feels it",push=.9)
    go("needles' rubbing at half","nothing measured yet; range 0.7 to 2 of what we count",A=dict(needle=a["needle"]/2)); go("no needle bearing (ball thrust bearing's friction instead)","redrawing: only to show what the needles cost",A=dict(needle=0.))
    go("drag at standstill (seals, grease, preload) at half","hand push of a knee with this motor size: 1.1 Nm measured, ours 1.2",A=dict(T_h=a["T_h"]/2,T_pre=a["T_pre"]/2)); go("drag that grows with speed at 0.6","lower end of its bounds; field and grease losses",A=dict(c_e=a["c_e"]*.6)); go("drag that grows with speed at 0","no field or grease loss with speed at all: the most a better magnet circuit could win",A=dict(c_e=0.))
    go("brake held open with half the watts","needs a smaller gap than drawn or a higher coil",W=dict(brake_walking=W0["brake_walking"]/2)); go("fans at 1.0 l/s, not at full","only while the leg is cool",W=dict(fans_full=2.1)); go("drive boards at the maker's own fit","loss factor 1.0, not 1.45",fit=1.)
    G=D.geometry()
    for l in(3.,5.,6.): go(f"lead {l:g} mm in both screws","redrawing; torque of the motor rises, speed falls",G={j:dict(lead_mm=l) for j in("knee","ankle")})
    for k in(1.1,1.2): go(f"both cranks {k:g} times as long","redrawing; does not fit today",G={j:dict(crank_mm=G[j]["crank_mm"]*k) for j in("knee","ankle")})
    go("all that needs no redrawing: half brake, maker's fit, half needles, drags at 0.6 and half","if every measurement turns out well",A=dict(needle=a["needle"]/2,T_h=a["T_h"]/2,T_pre=a["T_pre"]/2,c_e=a["c_e"]*.6),W=dict(brake_walking=W0["brake_walking"]/2),fit=1.)
    [v.pop("_m") for v in o.values()]; return o
def main(): return dict(made_from=leg.fingerprint(),kind="computed",michigan=michigan(),open_source_leg=osl(),saving_80_kg=saving())
def check():
    F=json.load(open(HERE+"/hungry.json")); m=michigan(); pub={"0.9 m/s":236.7,"1.1 m/s":192.1,"1.3 m/s":298.7,"1.6 m/s":389.4}; bad=[]; b=saving()["as it is"]["minutes"]
    for ok,x in [(F["made_from"]==leg.fingerprint(),"hungry.json is from the solids as they are now"),(b==F["saving_80_kg"]["as it is"]["minutes"],"nothing left changed after the list")]+[(abs(m[k]["peak_knee_W"]/p-1)<.3,f"{k}: knee's peak power from the read curves {m[k]['peak_knee_W']} W, printed {p}") for k,p in pub.items()]: print("ok  " if ok else "FAIL",x); bad+=[x]*(not ok)
    return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/hungry.json","w"),indent=1,default=float)
    for k,v in o["michigan"].items(): print(k,v)
    print("OSL",o["open_source_leg"]); [print(k,v) for k,v in o["saving_80_kg"].items()]
