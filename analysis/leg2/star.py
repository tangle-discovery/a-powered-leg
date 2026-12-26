"""python analysis/leg2/star.py     both motors in star against delta: the maker's own values, speed and moment at 100, 60 and 10 % charge, what the strides then ask, and how a shorted motor brakes. About a minute. Writes star.json.
Values: TQ ILM50x14 data sheet, table 'characteristics interconnection variants': the maker sells both, as star-parallel and delta-parallel. Currents are amplitudes, as the sheet defines them; rms of one lead is 1/1.414 of that."""
import json,os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import numpy as np, drive as D, motor as M
PI=np.pi; W=("delta-parallel","star-parallel"); NM={24:(6667,3849),36:(10000,5774),48:(13333,7698)}; o={}
a,b=(M.SHEET[w] for w in W); o["sheet"]=dict(source=M.TQ,delta=a,star=b,ratio=dict(torque_per_ampere=round(b["kT"]/a["kT"],3),resistance=round(b["RTT"]/a["RTT"],3),inductance=round(b["LTT"]/a["LTT"],3),rated_current=round(b["Ir"]/a["Ir"],3)),no_load_rpm_at_V={str(v):dict(delta=x,star=y,ratio=round(y/x,3)) for v,(x,y) in NM.items()},theory=dict(sqrt3=1.732,three=3,one_by_sqrt3=.577),no_load_V_per_rad_s={"delta":round(48/(13333*PI/30),4),"star":round(48/(7698*PI/30),4)})
g=D.geometry(); o["speed_and_moment"]={}
for w in W:
    m=M.motor(w); o["speed_and_moment"][w]={}
    for ch in(100,60,10):
        k=D.pack(ch); V=k["V0"]-15*k["R"]; sp=lambda T:next((n for n in np.arange(1500,20,-5) if M.Tmax(m,n,V*D.A["mod"],70.,Imax=D.stage()["Ipk"])>=T),0); r={}
        for j,ang in(("knee",(0,60)),("ankle",(0,-15))):
            for t in(.1,.6,1.2): r[f"{j}_deg_s_at_{t}_Nm_motor"]={str(q):round(float(np.degrees(min(sp(t),12000*PI/30)*g[j]["lead_mm"]/2/PI/D.arm(j,q)[1]))) for q in ang}
        o["speed_and_moment"][w][f"{ch} %"]=dict(motor_rpm={str(t):round(min(sp(t),12000*PI/30)*30/PI) for t in(.1,.6,1.2)},**r)
    o["speed_and_moment"][w]["standing_peak_Nm"]={j:round(float(D.still(j,q,wiring=w)[0]),1) for j,q in(("knee",60),("ankle",0))}
C=D.cases(); o["strides"]={}
for n in[k for k in C if k[0]!="_"]:
    for mass in(60,80,100):
        for ch in(60,10):
            for w in W:
                z=D.run(C[n],mass,ch,90.,90.,w)
                for j in("knee","ankle"):
                    q=D.gap(z,j); o["strides"].setdefault(n,{}).setdefault(f"{mass} kg, {ch} %",{}).setdefault(j,{})[w]=dict(asks_Nm=round(q["asks_Nm"],1),gives_Nm=round(q["gives_Nm"],1),why=q["why"],lead_A_rms=round(float(np.sqrt(D.mean(z[j]["I"]**2)/2)),1),stage_W=round(D.mean(z[j]["Pst"]),2),copper_W=round(D.mean(z[j]["Pcu"]),2))
s={}
for w in W:
    q=M.SHEET[w]; R,L_,psi=q["RTT"]/2,q["LTT"]/2,q["kT"]/1.5/10; n=np.arange(1,1257.); we=10*n; T=1.5*10*psi**2*we*R/(R*R+(we*L_)**2); i=int(T.argmax()); s[w]=dict(all_three_leads_shorted=dict(Nm_per_rad_s_at_low_speed=round(1.5*100*psi**2/R,4),peak_Nm=round(float(T[i]),2),at_rpm=round(n[i]*30/PI),amplitude_A_at_high_speed=round(psi/L_)))
s[W[0]]["two_leads_shorted"]="one phase alone: a third of that, mean"; s[W[1]]["two_leads_shorted"]="two phases in series: half of that, mean"
s["note"]="Same copper and magnets: with all three leads joined (stage's lower switches closed, or crushed cable) star and delta brake alike. With only two leads joined star brakes 1.5 times as hard as delta. Half and third hold at low speed, resistance only; iron and cogging left out."
o["shorted"]=s; json.dump(o,open(H+"/star.json","w"),indent=1)
if __name__=="__main__":
    print("sheet, star over delta:",o["sheet"]["ratio"],"no-load speed",[v["ratio"] for v in o["sheet"]["no_load_rpm_at_V"].values()])
    for w in W: print(w,{k:(v["motor_rpm"] if "motor_rpm" in v else v) for k,v in o["speed_and_moment"][w].items()}); print("   ",{k:v for k,v in o["speed_and_moment"][w]["10 %"].items() if k!="motor_rpm"})
    print("strides in which star gives less than delta by more than 1 Nm, or more:")
    for n,S in o["strides"].items():
        for k,v in S.items():
            for j,x in v.items():
                p,q=x[W[0]],x[W[1]]
                if abs(p["gives_Nm"]-q["gives_Nm"])>1: print("  ",n,k,j,"asks",q["asks_Nm"],"delta",p["gives_Nm"],p["why"],"star",q["gives_Nm"],q["why"])
    m=lambda w,j:max(v[j][w]["lead_A_rms"] for S in o["strides"].values() for v in S.values()); print("largest A rms in a lead over a stride:",{w:{j:m(w,j) for j in("knee","ankle")} for w in W}); print("shorted:",s)
