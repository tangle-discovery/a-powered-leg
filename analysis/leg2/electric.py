"""Can the battery, its bars and wires, and the two motor drives (moteus n1, v2/n1) carry what the leg asks?   Nothing here is built or measured by us.
python analysis/leg2/electric.py       electric.json (drive.py and evening.py read its "for_evening") and the headline; about a minute
Drive losses and heat: the maker's own fitted model, github.com/mjbots/moteus commit 5d9c669, fw/fet_thermal_model.h and fw/moteus_hw.cc (family 1): six transistors, their copper, the board. His runs reach 57 A at a standstill
and 36 V; beyond 57 A this is his model stretched. He has made it pessimistic on purpose (copper 10 %, junctions 29 to 63 % worse than fitted). Currents: drive.py. Bars and wires: the solids of v2."""
import sys,json,math,os; sys.dont_write_bytecode=True
import numpy as np; from numba import njit
import leg,drive as D
from leg import HERE
SRC="https://github.com/mjbots/moteus/tree/5d9c6693123a68a71894b2b1acdaa12868313307"
# ---------------------------------------------------------------- the maker's model
P=dict(rds=.0019,tc=.0053,qsw=2.8e-8,rjp=[6.884,9.315,7.252,10.25,8.565,11.41],tau=[.2298,.3109,.242,.3423,.2859,.3808],gt=[.1,4.536e-5,.001953,.02589,9e-6,9e-6],ga=[.001897,.02614,.01089,.0005683,.006963,.02242],
    cp=.4548,ct=.8431,cb=.5,gtb=.004178,g0=9e-6,scale=.5247,rx=.001761,eV=3.79e-7,eVA=2.669e-9,eA2=3.929e-8,dt=9.453e-8,pair=[(0,1,.2077),(1,3,.04999),(2,3,.1738),(2,4,.1091),(4,5,.09596)],shunt=.0005,f=20e3,hs=(.150,.200),ls=(.150,.100))
def loss(i,V,Tj,p=P):
    """watts in each of the six transistors, i: peak of the sine in a line [A], current turning. Even numbers high side, odd low side, as the maker averages them"""
    m,q=i/math.pi,i*i/4; W=np.zeros(6)
    for k in range(6):
        R=p["rds"]*(1+p["tc"]*(Tj[k]-25))+p["rx"]+(p["shunt"] if k%2 else 0); a,b=p["ls"] if k%2 else p["hs"]
        W[k]=q*R+p["f"]*(p["eVA"]*V*m+p["eA2"]*q)+.5*V*m*p["qsw"]*(1/a+1/b)*p["f"]*p["scale"]+2*p["dt"]*p["f"]*m+.5*p["f"]*p["eV"]*V
    return W
def network(cool,p=P):
    """conductances between 6 coppers, thermistor's copper, board; cool: W/K from each copper through the comb to the frame"""
    G=np.zeros((8,8)); gf=np.zeros(8); ga=np.array(p["ga"]+[p["g0"]]*2)
    for a,b,g in p["pair"]: G[a,b]+=g; G[b,a]+=g
    for k in range(6): G[k,6]+=p["gt"][k]; G[6,k]+=p["gt"][k]; gf[k]=cool
    G[6,7]+=p["gtb"]; G[7,6]+=p["gtb"]; return G,gf,ga
def comb(joint):
    """W/K from one transistor's copper to the side frame through pad, comb, feet: computed from the drawn sizes"""
    top=1/(.0004/(.9*20e-6)+.0005/(3.*22e-6)+1/(1e4*22e-6)); top=max(top,.0)                      # moulding 0.4 thick at 0.9 W/mK, pad 0.5 at 3 W/mK, one dry face: assumed
    arm=lambda l,w,h:l/(160*w*h); foot=lambda a:1/(8e3*a)                                          # aluminium 160 W/mK; dry anodised joint under screws 8000 W/m2K: assumed
    if joint=="ankle": R=1/(2/(arm(.010,.0049,.003)+foot(2*4.1e-3*5.2e-3)))
    else: R=1/(3/(arm(.012,.0029,.003)+foot(3.6e-3*5.2e-3)))
    return top,R
@njit(cache=True)
def _run(I,dt,sub,V,T,dj,G,Gs,gf,ga,C,k1,rj,top,gc,Tf,Ta,n,c):
    """c: rds, tc, rx, shunt, eVA, eA2, eV, dt, f, qsw*scale/2*(1/a+1/b) high, the same low"""
    h=dt/sub; W=np.zeros(6); Ws=0.; m=-99.
    for r in range(n):
        m=-99.; Ws=0.
        for i in I:
            i=abs(i); a=i/math.pi; q=i*i/4
            for _ in range(sub):
                for k in range(6):
                    lo=k%2; W[k]=q*(c[0]*(1+c[1]*(T[k]+dj[k]-25))+c[2]+lo*c[3])+c[8]*(c[4]*V*a+c[5]*q)+V*a*c[8]*c[9+lo]+2*c[7]*c[8]*a+.5*c[8]*c[6]*V
                Tc=(top*T[:6].sum()+Tf*gc)/(6*top+gc); q8=G@T-Gs*T+gf*(Tc-T)+ga*(Ta-T); q8[:6]+=W; T+=h*q8/C; dj+=k1*(W*rj-dj); Ws+=W.sum()
            x=(T[:6]+dj).max(); m=max(m,x)
    return m,Ws/len(I)/sub
def heat(I,dt,V,Tframe,Tair,joint,n,T0=None,extra_top=None):
    """junction temperatures while the line's peak-of-sine current runs through the list I again and again, n times. Returns hottest junction of the last round, nothing, and mean watts"""
    top,Rc=comb(joint); top=extra_top or top; G,gf,ga=network(top); T=np.full(8,float(Tair if T0 is None else T0)); C=np.array([P["cp"]]*6+[P["ct"],P["cb"]]); sub=max(1,int(dt/.02)); g=lambda a:P["qsw"]*P["scale"]*.5*(1/a[0]+1/a[1])
    m,W=_run(np.asarray(I,float),dt,sub,V,T,np.zeros(6),G,G.sum(1),gf,ga,C,1-np.exp(-dt/sub/np.array(P["tau"])),np.array(P["rjp"]),top,1/Rc,float(Tframe),float(Tair),n,np.array([P["rds"],P["tc"],P["rx"],P["shunt"],P["eVA"],P["eA2"],P["eV"],P["dt"],P["f"],g(P["hs"]),g(P["ls"])]))
    return m,None,W
def steady(i,V,Tf,Ta,joint,extra_top=None):
    top,Rc=comb(joint); top=extra_top or top; G,gf,ga=network(top); Tj=np.full(6,80.)
    for _ in range(60):
        W=loss(i,V,Tj); A=np.diag(G.sum(1)+gf+ga)-G; A=np.block([[A,-gf[:,None]],[-gf[None,:],np.array([[gf.sum()+1/Rc]])]]); b=np.r_[ga*Ta,Tf/Rc]; b[:6]+=W; T=np.linalg.solve(A,b); Tj=.5*Tj+.5*np.minimum(T[:6]+W*np.array(P["rjp"]),400.)
    return float(Tj.max()),float(W.sum())
DAMP=dict(resistance_x=1.47,capacity_x=.906,source="Fenske 2025, https://publikationen.bibliothek.kit.edu/1000181067/171211165, laboratory cells with graphite and NMC622, ceramic separator, dew point -20 C against -40 C, read off the figures",carried_over="to an 18650 with a nickel-rich cathode: assumed")
LIMIT=140.                                                                                        # C: from here the firmware takes current away, at 165 it stops (fault 165, margin 25: its defaults)
def allowed(Tf,Ta,joint,V=33.,extra_top=None):
    lo,hi=0.,100.
    for _ in range(30): m=(lo+hi)/2; lo,hi=(m,hi) if steady(m,V,Tf,Ta,joint,extra_top)[0]<LIMIT else (lo,m)
    return lo
def pmax(V): return float(np.interp(V,(36,44),(1333.,667.)))                                         # W, one stage at 20 kHz: maker's docs/reference/hardware.md
# ---------------------------------------------------------------- battery, bars, wires
RHO=dict(copper=.0175,brass=.065,nickel=.087)                                                      # ohm mm2/m at 20 C, textbook
def wires():
    """(what, metal, length m, section mm2, how many in the loop, whose current)"""
    return [("nickel links between cells","nickel",.0197,1.24,8,"pack"),("end tabs","nickel",.0062,1.0,4,"pack"),("bridge between storeys","copper",.007,2.5,1,"pack"),("leads inside the pack, 2.2 over the sleeve","copper",.53,2.0,1,"pack"),("bus bars of the protection board","copper",.027,1.52,2,"pack"),
        ("sprung contacts and blades","brass",.012,2.4,2,"pack"),("battery leads to the ankle's stage, both ways","copper",.36,2.0,1,"ankle"),("battery leads to the knee's stage, both ways","copper",.18,2.0,1,"knee"),("three motor wires, each, knee","copper",.25,2.5,1,"line"),("three motor wires, each, ankle","copper",.20,2.5,1,"line")]
FETS=dict(parallel=4,series=2,Rds=.0015)                                                          # protection board: 4 and 4 transistors 5x6, 1.5 mohm hot: assumed, sort not chosen
def loop(): return {w[0]:RHO[w[1]]*w[2]/w[3]*w[4]*1.2 for w in wires()}
def main():
    o=dict(made_from=leg.fingerprint(),source=SRC,limit_C=LIMIT); c=D.cases(); say=[]
    # 1. minutes, not peaks
    o["heat_path"]={j:dict(top_W_K=round(comb(j)[0],4),comb_to_frame_K_W=round(comb(j)[1],2)) for j in("ankle","knee")}
    o["steady_peak_of_sine_A"]={j:{str(T):dict(comb=round(allowed(T,T,j),1),comb_as_good_as_the_makers=round(allowed(T,T,j,extra_top=.1),1)) for T in(40,60,80,100)} for j in("ankle","knee")}
    o["bare_board_still_air_A"]={str(T):round(allowed(T,T,"knee",extra_top=1e-6),1) for T in(25,40,60)}
    S={}
    for cn,minutes in(("stair_up",(.25,10)),("level_1.25",(10,)),("level_1.6",(10,))):
        for m in(80,100):
            for ch in(60,10):
                z=D.run(c[cn],m,ch,90.,90.,D.wired()); dt=z["T"]/100; V=float(np.mean(z["V"])); r={}
                for j in("knee","ankle"):
                    I=np.asarray(z[j]["I"],float); r[j]=dict(peak_A=round(float(I.max()),1),rms_as_peak_of_sine_A=round(float(np.sqrt(np.mean(I**2))),1),peak_W=round(float(np.max(z[j]["Pe"])),0),regen_W=round(float(-np.min(z[j]["Pe"])),0))
                    for t in minutes: h=heat(I,dt,V,60.,60.,j,int(t*60/z["T"])+1); r[j][f"junction_after_{t:g}_min_C"]=round(h[0],1); r[j]["stage_W"]=round(h[2],1)
                    g=D.gap(z,j); r[j].update(short_Nm=round(g["short_Nm"],1),peak_ask_Nm=round(g["peak_ask_Nm"],1),why=g["why"])
                both=np.asarray(z["knee"]["Pe"])+np.asarray(z["ankle"]["Pe"]); r.update(V_min=round(float(np.min(z["V"])),1),both_peak_W=round(float(both.max()),0),pack_peak_A=round(float((both/np.asarray(z["V"])).max()),1),pack_rms_A=round(float(np.sqrt(np.mean((both/np.asarray(z["V"]))**2))),1)); S[f"{cn}|{m}|{ch}"]=r
    o["strides_frame_and_air_60C"]=S
    # 2. the knee's 73 A for a tenth of a second from hot, and the power limits
    pk=73.4; o["peak_73A"]={f"{ms} ms from {T0} C":round(heat([pk],ms/1000,33.,60.,60.,"knee",1,T0=T0)[0],1) for ms in(100,200,400) for T0 in(60,100)}
    b=D.pack(10); full=D.pack(100); Pb=b["V0"]**2/4/b["R"]; I26=min((b["V0"]-26)/b["R"],35.)
    o["power_limits"]=dict(one_stage_at_10pct_W=round(pmax(b["V0"])),one_stage_full_pack_W=round(pmax(full["V0"])),pack_at_10pct_down_to_26V_W=round(26*I26 if I26<35 else (b["V0"]-35*b["R"])*35),pack_at_10pct_A=round(I26,1),full_pack_35A_W=round((full["V0"]-35*full["R"])*35),note="the pack binds before either stage in the evening; the stage's own cap falls to its lowest with a full pack")
    # capacitors on the bus of one stage
    C=38*4.7e-6*.45; o["bus_capacitors"]=dict(count=38,uF_marked=179,uF_at_36V=round(C*1e6),note="45 % left at 36 V: assumed for 100 V 1206 parts",ripple_V_at_20A=round(20*.25/(2*20e3*C),2),ripple_V_at_73A=round(73.4*.25/(2*20e3*C),2),ripple_A_each_at_20A_rms=round(.6*20/38,2))
    # bars and wires
    L_=loop(); rms={"pack":max(v["pack_rms_A"] for v in S.values()),"line":max(max(v[j]["rms_as_peak_of_sine_A"] for j in("knee","ankle")) for v in S.values())/2**.5}; rms["knee"]=rms["ankle"]=rms["pack"]
    o["wires"]={w[0]:dict(section_mm2=w[3],mohm=round(L_[w[0]]*1000,2),rms_A=round(rms[w[5]],1),A_per_mm2=round(rms[w[5]]/w[3],1),W=round(L_[w[0]]*rms[w[5]]**2,2)) for w in wires()}
    Rf=FETS["Rds"]*FETS["series"]/FETS["parallel"]; pack=sum(L_[w[0]] for w in wires() if w[5]=="pack")+Rf+.001; o["pack_resistance"]=dict(cells_at_10pct_mohm=round((b["R"]-D.WIRE_R)*1000),bars_wires_transistors_fuse_mohm=round(pack*1000,1),assumed_in_drive_py_mohm=round(D.WIRE_R*1000,1),protection_board_W_at_35A=round(Rf*35**2,2))
    o["cells"]=dict(max_A=35,V_open_10pct=round(b["V0"],1),V_at_35A_10pct=round(b["V0"]-35*b["R"],1),heat_W_at_rms=round((b["R"]-D.WIRE_R)*rms["pack"]**2,1))
    # charging through the knee node
    Ic=2.6; o["charging"]=dict(A=Ic,V=42.0,W=round(Ic*42),hours=round(2.6/Ic*1.25,2),supply_lead=dict(section_mm2=.5,length_m=.62,mohm=round(.0175*1.2*.62/.5*1000,1),W=round(.0175*1.2*.62/.5*Ic**2,2),A_per_mm2=round(Ic/.5,1)),verdict="0.5 mm2 is enough for charging at 1 C (2.6 A) and for the node's own watt; the charge fuse is 4 A; both boards must refuse to walk while the charger is on")
    # 3. battery dead
    MO=dict(psi=.030/(1.5*10),L=71e-6/2,R=.032,p=10); isc=MO["psi"]/MO["L"]
    def drag(rpm): w=rpm*math.pi/30*MO["p"]; return 1.5*MO["p"]*MO["psi"]**2*w*MO["R"]/(MO["R"]**2+(w*MO["L"])**2)
    r=60.; swing=300/6.                                                                            # knee: motor turns per joint turn about 70; swing at 300 deg/s
    o["battery_dead"]=dict(short_circuit_A=round(isc,1),motor_drag_shorted_Nm={str(n):round(drag(n),3) for n in(50,200,500,1000,2000,3500)},knee_Nm_shorted_at_30_deg_s=round(drag(30/6*70)*70,1),knee_Nm_shorted_at_300_deg_s=round(drag(swing*70)*70,1),
        answer="Without power the stage's transistors are open: it cannot short the windings (its brake state needs its supply). The wearer is held by the spring-closed brake, which needs no current. Open windings leave the swing nearly free once the brake is lifted by hand; shorted ones would drag as listed, 58 Nm at the very most. So: brake closed, windings open. A contact at the hand lever that shorts them is proposed since 24 December, see states.json, lever. While the bus still has 10 V or more the stage can be told to short them, and the main board does so before it lets go.",
        cannot="It cannot drive the brake: that is Q1 on the main board, so the brake falls shut when that board loses its supply, whatever the stages do.")
    # 4. encoders
    o["encoders"]=dict(reads="AS5047x, AS5048B, AS5600, AksIM-2, AMT21x, AMT22x, MA600, MA732, BiSS-C, iC-PZ, Orbis, quadrature, sine/cosine, Hall (docs/reference/encoders.md)",drawn="chip 4 x 4 over a 6 mm magnet on the shaft, 4 wires",verdict="An MA600 or MA732 (3 x 3, SPI) or an AS5047P suits the magnet, but SPI needs 6 wires: 3.3 V, ground, clock, data out, data in, select. With 4 wires only the slow I2C chips work, too slow for 5,700 turns a minute. The drives' owner must draw 6 wires and a 3 x 3 chip; the stage's 8-way port has the pins.")
    o["cannot"]=["hold 100 A for long: see steady_peak_of_sine_A","let its board pass 75 C: by the maker's defaults (servo.fault_temperature 75, margin 25, derate_current_A -20) current is cut from 50 C, none is left from 70.8 C, and it faults at 75. steady_peak_of_sine_A counts the transistors only, not this limit: see stage_choice.py","give more than 1333 W, 667 W above 44 V","survive swapped battery leads or being plugged in live: the pack must charge the bus gently first","take back energy with a full pack when the protection board refuses: it then heats the motor's windings, and stops at 54 V","work in daylight: a regulator on it is upset by light, so the covers must be dark","short the windings or lift the brake once its supply is gone"]
    # 5. a cell wound in damp air (making/cell.json): resistance x 1.47, capacity x 0.906, read from fig. 3b and 5b of the moisture study; the climb of stairs with the same ampere-hours already used
    B=dict(good=(1.,1.),damp=(DAMP["resistance_x"],DAMP["capacity_x"])); o["spoiled_cell"]=dict(**DAMP,stairs={})
    for m in(60,70,80,100):
        for nm,(r_,q_) in B.items():
            left=100-(100-10)/q_ if nm=="damp" else 10.; left30=100-70/q_
            for ch,lab in((30. if nm=="good" else left30,"30"),):
                k=D.pack(ch); k=dict(k,R=(k["R"]-D.WIRE_R)*r_+D.WIRE_R); z=D.run(c["stair_up"],m,ch,90.,90.,D.wired(),pk=k); o["spoiled_cell"]["stairs"].setdefault(str(m),{})[nm]=dict(charge_left_pct=round(ch,1),pack_mohm=round(k["R"]*1000),V_min=round(float(np.min(z["V"])),1),**{j:dict(gives_Nm=round(D.gap(z,j)["gives_Nm"],1),asks_Nm=round(D.gap(z,j)["asks_Nm"],1),short_Nm=round(D.gap(z,j)["short_Nm"],1),peak_given_Nm=round(float(np.max(np.abs(z[j]["give"]))),1)) for j in("knee","ankle")})
    o["spoiled_cell"]["empty_at_pct_of_a_good_pack"]=round(100*(1-DAMP["capacity_x"]),1)
    # for drive.py: Rds as one number for conduction, t_sw for all that grows with V x I
    R=(P["rds"]*(1+P["tc"]*75)+P["rx"]+P["shunt"]/2); V=33.; f=lambda i:float(loss(i,V,[100.]*6).sum()); tail=f(20.)-1.5*R*400-f(0.)
    o["for_evening"]=dict(name="moteus n1",Ipk=100.,I_cooled=o["steady_peak_of_sine_A"]["ankle"]["60"]["comb"],I_uncooled=o["bare_board_still_air_A"]["40"],P_peak_W=1333.,Rds=round(R,5),t_sw=round(tail/(V*20*20e3)*math.pi/3,10),f_sw=20e3,P_idle=round(.5+f(0.),2))
    o["for_evening"]["check"]={str(i):round(f(i),2) for i in(10,20,40,73)}
    json.dump(o,open(HERE+"/electric.json","w"),indent=1); return o
if __name__=="__main__":
    o=main(); print(json.dumps({k:v for k,v in o.items() if k not in("strides_frame_and_air_60C","cannot","source","encoders")},indent=0)[:5200]); print("\n".join(k+" "+json.dumps(v) for k,v in o["strides_frame_and_air_60C"].items()))
