"""Torque, speed, spring and electricity of the knee and ankle drives of the leg in v2, through their whole travel.
python drive.py            drive.json and the headline
python drive.py --check    the stored file, hand sums, and a second way through the same sums
Cranks, trunnions, lead, spring discs: measured on the solids by leg.py. Motor: motor.py. Drive stage: stage() reads electric.json, whose owner chose it.
The solver: at each of 101 instants of a stride, how much of the asked joint torque can the drive give, with everything between the cell and the joint counted. The knee is served first."""
import sys,json,os,math,functools
import numpy as np
from numba import njit
import leg; from leg import L,HERE,ROOT,geometry,arm
import motor as M
PI=math.pi; MISU="https://assets.rs-online.com/v1700518382/Datasheets/04a8fed683c4806634d7a520707b89d3.pdf"
# ---------------------------------------------------------------- what is assumed, in one place
A=dict(mu_pin=.05,r_eye=.005,          # friction of the eye and trunnion bushes
 mu_thrust=.002,d_thrust=.010,         # ball bearing that takes the pull, usual value for angular contact
 needle=3.9e-5,needle_pow=-.4,         # Nm per N at 2000 rpm of the needle bearing that takes the push (knee held straight, ankle's push-off), and how it falls with speed: through SKF's friction model as drag.py works it out (3.0 to 4.7e-5 at 2000 rpm, 6.5 to 11 at 300), its constants for roller thrust bearings, rather low for needles
 T_pre=.010,T_h=.0195,c_e=5.1e-5,      # screw preload torque (MISUMI: 1.0 Ncm or less); motor drag that gives the sheet's 87 % best efficiency, half constant, half growing with speed
 weaken=1.,                            # 1: current against the magnets when the voltage asks for it. The drive board can do it but ships with it OFF, and it needs a calibration
 mod=.95,                              # share of the bus the stage can use
 P_board=3.6)                          # W, boards 3.1 and knee node 0.5 awake: their owner's count, 24 December; published 1 to 2 W, Open Source Leg
SCREW_MU=.006                          # SKF rolled ball screws, friction in its efficiency formula: read by the parent (screws.json)
def eta(d0,lead,mu=SCREW_MU):
    """practical efficiency pushing and being pushed: SKF's formulas, 90 % of theory"""
    x=PI*d0*mu/lead; return .9/(1+x),.9*(1-x)
CELL=json.load(open(ROOT+"/analysis/leg2/cell_p26a.json")); AGE=1.5; WIRE_R=.030             # an old cell has half as much resistance again, wiring 30 mOhm: assumed
def pack(charge,cells=10,age=AGE,strings=1):
    q=CELL["charge_left_pct"][::-1]; a,b=(np.interp(charge,q,CELL[k][::-1]) for k in("V_at_0.52A","V_at_20A")); r=(a-b)/19.48
    if charge>90: a=a+(charge-90)*.0118                                                        # the maker's curves start at 90 %; 100 % is 4.137 + 0.02 V: the slope from 80 to 90 % goes on
    return dict(V0=float(a+.52*r)*cells,R=float(r*age)*cells/strings+WIRE_R,Vcut=CELL["cut_off_V"]*cells,Imax=CELL["max_discharge_A"]*strings)
@functools.lru_cache(None)
def stage():
    """the drive stage. From electric.json when its owner has written it; until then the maker's table"""
    d=dict(name="moteus n1",Ipk=100.,I_cooled=26.,I_uncooled=9.,P_peak_W=1300.,Rds=.0030,t_sw=60e-9,f_sw=30e3,P_idle=.5,from_="maker's table, github.com/mjbots/moteus README; losses assumed until electric.py has them",kind="published, losses assumed"); f=HERE+"/electric.json"
    if os.path.exists(f):
        e=json.load(open(f)).get("for_evening") or {}
        if e: d.update(e,from_="analysis/leg2/electric.json",kind="computed")
    return d
# ---------------------------------------------------------------- the series spring, from its forty discs
@functools.lru_cache(None)
def spring():
    p=leg.one("spring","disc_spring","[Dd]isc spring"); V=leg.verts("spring",p["id"],world=False); r=np.hypot(V[:,0],V[:,1]); z=V[:,2]; De,Di=2*r.max(),2*r.min(); H=z.max()-z.min()
    e=z[r<r.min()+.13]; t=e.max()-e.min(); h=(H-t)/(1-.2/((De-Di)/2)); g=geometry()["ankle"]; u=np.array([g["eye"][0]-g["trunnion"][0],0,g["eye"][1]-g["trunnion"][1]]); u/=np.linalg.norm(u); s=np.array([(T[:,3]-np.array([g["trunnion"][0],0,g["trunnion"][1]]))@u for T in p["T"]]); up=np.array([T[:,2]@u for T in p["T"]]); k=np.argsort(s); up=np.sign(up[k]); s=s[k]
    runs=[1]; 
    for a,b in zip(up[:-1],up[1:]):
        if a==b: runs[-1]+=1
        else: runs.append(1)
    pitch=float(np.median(np.diff(s)[up[:-1]==up[1:]])); groups=len(runs); nest=int(round(len(s)/groups)); side=groups//2
    st=leg.one("spring","stop_sleeve","[Ss]top sleeve"); Z=leg.verts("spring",st["id"],world=False)[:,2]; sleeve=Z.max()-Z.min()
    W=lambda id:(lambda q:q.max()-q.min())(leg.verts("spring",id,world=False)[:,2])
    room=side*(nest*pitch+h)+2*W("shim")+2*W("thrust_washer"); stop=room-sleeve
    return dict(De=De,Di=Di,t=t,h=h,nest=nest,groups_a_side=side,discs=len(s),stop_mm=float(min(stop,side*h)),flat_mm=float(side*h),drawn_stop_gap_mm=float(stop))
E_ST,NU=206e3,.3
def disc_force(x,s=None,E=E_ST):
    """force [N] of the stack squeezed by x mm: Almen and Laszlo's formula for one cone, nested discs side by side, groups in a row. Rub between nested discs left out"""
    s=s or spring(); d=s["De"]/s["Di"]; t,h=s["t"],s["h"]; K1=((d-1)/d)**2/PI/((d+1)/(d-1)-2/math.log(d)); y=np.asarray(x,float)/s["groups_a_side"]
    return s["nest"]*4*E/(1-NU**2)*t**4/(K1*s["De"]**2)*(y/t)*((h/t-y/t)*(h/t-y/2/t)+1)
@functools.lru_cache(None)
def _sp():
    s=spring(); x=np.linspace(0,s["stop_mm"],200); F=disc_force(x); return x,F,np.concatenate([[0],np.cumsum((F[1:]+F[:-1])/2*np.diff(x))])/1000
def spring_give(F):
    """mm the spring gives under F newtons (either way); the metal stop takes what is above. And joules held"""
    x,f,e=_sp(); a=np.interp(np.abs(F),f,x); return np.sign(F)*a,np.interp(a,x,e)
# ---------------------------------------------------------------- what the body asks
MASS=(60,70,80,90,100,110)
@functools.lru_cache(None)
def cases():
    """per kg of body weight: level walking, stairs (analysis/gait/gait.json, the leg's own weight in it) and ramps (Nuckols 2020, 8 people, 1.25 m/s, CC0)"""
    import scipy.io as sio; D=json.load(open(ROOT+"/analysis/gait/gait.json"))["cases"]; o={}
    for k in("level_0.8","level_1.25","level_1.6","stair_up","stair_down"):
        c=D[k]; o[k]=dict(T=c["stride_s"],knee=np.array(c["knee_deg"]),ankle=np.array(c["ankle_deg"]),mknee=np.array(c["knee_Nm_per_kg"]),mankle=np.array(c["ankle_Nm_per_kg"]),source=c["source"].split(". ")[0][:160])
    S=sio.loadmat(ROOT+"/analysis/gait/data/nuckols2020_summary_CC0.mat",squeeze_me=True,struct_as_record=False)["Summary"].walk; ref=o["level_1.25"]
    def sgn(a,b): return 1. if np.corrcoef(a,b)[0,1]>0 else -1.
    sg={(j,m):sgn(getattr(getattr(S.level,J),m).Mn,ref[k]) for j,J in(("knee","KNEE"),("ankle","ANK")) for m,k in(("Ang",j),("Mom","m"+j))}
    zero=float((ref["ankle"]-np.array(S.level.ANK.Ang.Mn,float)*sg["ankle","Ang"]).mean())          # their ankle angle counts from another zero, 72 degrees away: set so that their level walk and ours have the same mean
    for n,k in(("up10","ramp_up_10"),("up15","ramp_up_15"),("down10","ramp_down_10"),("down15","ramp_down_15")):
        c=getattr(S,n); g=lambda J,m,j:np.array(getattr(getattr(c,J),m).Mn,float)*sg[j,m]; a,v=np.array(c.KNEE.Ang.Mn,float),np.array(c.KNEE.Vel.Mn,float); T=float(np.abs(np.gradient(a,.01)).max()/np.abs(v).max()); T=T*180/PI if T<.1 else T/57.29578 if T>10 else T
        o[k]=dict(T=T,knee=g("KNEE","Ang","knee"),ankle=g("ANK","Ang","ankle")+zero,mknee=g("KNEE","Mom","knee"),mankle=g("ANK","Mom","ankle"),source=f"Nuckols 2020, mean of 8 people, treadmill at {n[-2:]} % grade {'up' if n[0]=='u' else 'down'}, 1.25 m/s, https://zenodo.org/records/3986714")
    o["_level_nuckols"]=dict(ankle_zero_deg=zero,ankle_peak=float((S.level.ANK.Mom.Mn*sg["ankle","Mom"]).max()),knee_peak=float((S.level.KNEE.Mom.Mn*sg["knee","Mom"]).max()))
    return o
PUSH=(1.51,1.2)          # Nm/kg at push-off, level 1.25 m/s: able-bodied (gait.json) and what wearers of the Open Source Leg did (https://pmc.ncbi.nlm.nih.gov/articles/PMC7581510/, table 2). Always quoted together
def soft(c):
    """the same stride with the ankle's moment scaled to the wearers' push-off"""
    return dict(c,mankle=np.asarray(c["mankle"])*PUSH[1]/PUSH[0])
_SM={}
def smooth(y,nh=14):
    k=np.asarray(y,float).tobytes(); 
    if k not in _SM: _SM[k]=_smooth(y,nh)
    return _SM[k]
def _smooth(y,nh):
    y=np.asarray(y,float); s=np.linspace(0,1,101); ramp=y[-1]-y[0]; y=y-ramp*(s-.5); c=np.fft.rfft(y[:-1])/100; k=np.arange(len(c)); c=c*(k<=nh); w=2j*PI*k; e=np.exp(np.outer(s,w)); f=np.where(k==0,1,2); return [(e@(f*c*w**n)).real for n in(0,1,2)]
def demand(c,j,m,g=None):
    """joint torque, lever arm, joint speed (extension and toes-down positive), at 101 instants. g: changes to the drive (crank_mm, lead_mm, ...)"""
    a,d,dd=smooth(c[j]); lo,hi=geometry()[j]["range_deg"]; hit=(a<lo)|(a>hi); a=np.clip(a,lo,hi); d=np.where(hit,0,d); dd=np.where(hit,0,dd); w=-np.radians(d)/c["T"]; ac=-np.radians(dd)/c["T"]**2
    return dict(T=c["T"],deg=a,tj=np.asarray(c["m"+j],float)*m,w=w,ac=ac)
def reach(j,deg,g):
    if not g or "crank_mm" not in g: return arm(j,deg)[1]/1000
    G=geometry()[j]; a=np.radians(G["crank_dir_deg"]+deg); r=g["crank_mm"]; x=G["axis"][0]+r*np.cos(a)-G["trunnion"][0]; z=G["axis"][1]+r*np.sin(a)-G["trunnion"][1]; return np.abs(r*np.cos(a)*z-r*np.sin(a)*x)/np.hypot(x,z)/1000
_H=json.load(open(HERE+"/helper-spring.json")); _on=[k for k,x in enumerate(_H["angle"]) if x>=_H["engages_at"]]
BASE=dict(ankle=dict(rigid=True,parallel_curve=[[_H["angle"][k] for k in _on],[_H["torque_no_friction"][k] for k in _on]]),knee={})      # the ankle as decided 24 Dec: no spring in line with the screw; the helper as its owner writes it. Lead and crank come from the solids
def laid(j,g):
    """a change g laid over the leg as decided; any word about a helper spring replaces the helper"""
    b=dict(BASE[j]); g=g or {}
    if any(k.startswith("parallel") for k in g): b.pop("parallel_curve",None)
    b.update(g); return b
def helper_from_discs(deg,at=_H["engages_at"],lever=18.,h=.85):
    """the same torque from the drawn discs: Almen and Laszlo, single discs in a row. Thickness measured between the cone's faces; the free cone 0.85 is the owner's (assumed size; the discs are drawn already squeezed). How far they are squeezed at the start is set by the owner's first moment, so only the rest of the curve is a check"""
    d=leg.one("ankle","disc_up","wide side up"); V=leg.verts("ankle",d["id"],world=False); r=np.hypot(V[:,0],V[:,1]); z=V[:,2]; n=sum(p["n"] for p in leg.parts() if p["module"]=="ankle" and p["id"].startswith("disc_")); mid=(r>r.min()+1)&(r<r.max()-1); lo=mid&(z<z.mean()); hi=mid&(z>z.mean()); t=float(np.polyval(np.polyfit(r[hi],z[hi],1),12.)-np.polyval(np.polyfit(r[lo],z[lo],1),12.)); Q=dict(De=2*r.max(),Di=2*r.min(),t=t,h=h,nest=1,groups_a_side=n); deg=np.asarray(deg,float); xs=np.linspace(0,.6,400)*h*n; x=np.interp(_H["preload_torque"],disc_force(xs,Q)*lever/1000,xs)+lever*np.radians(deg-at); return np.where(deg>=at,disc_force(x,Q)*lever/1000,0.),Q
def helper(deg,g):
    """torque of the spring beside the ankle [Nm]: a step where it meets (its preload), then a straight rise; or a curve [[deg],[Nm]]. The step is spread over one degree"""
    deg=np.asarray(deg,float); a=g.get("parallel_from_deg",0.)
    if g.get("parallel_curve"): x,y=g["parallel_curve"]; return np.interp(deg,[x[0]-1.]+list(x),[0.]+list(y))
    k=g.get("parallel_Nm_per_deg",0.); s=g.get("parallel_step_Nm",0.); return np.maximum(0,deg-a)*k+s*np.clip(deg-a+1,0,1)
def rows(j,q,g=None):
    """what the motor sees: load, arm, speed and acceleration of the screw, the ankle's spring counted"""
    g=g or {}; G=geometry()[j]; l=(g.get("lead_mm") or G["lead_mm"])/1000; r=reach(j,q["deg"],g); tp=np.zeros(101)
    if j=="ankle": tp=helper(q["deg"],g)
    v=q["w"]*r; dt=q["T"]/100; acc=q["ac"]*r
    if j=="ankle" and not g.get("rigid"):
        x,_=spring_give((q["tj"]-tp)/r); dx=np.gradient(np.r_[x[-3:-1],x,x[1:3]])[2:-2]/dt/1000; dx=np.convolve(np.r_[dx[-3:-1],dx,dx[1:3]],[.1,.2,.4,.2,.1],"valid"); v=v+dx; acc=acc+np.gradient(dx)/dt
    if g.get("series_N_mm"):                                                          # a straight spring in line with the screw: only the screw's speed changes, the pull is the same
        x=smooth((q["tj"]-tp)/r/g["series_N_mm"]/1000); v=v+x[1]/q["T"]; acc=acc+x[2]/q["T"]**2
    n=2*PI/l; return np.ascontiguousarray(np.vstack([q["tj"]-tp,r,q["w"],v*n,acc*n]))
def params(j,m,Tw,st=None,g=None,free_torque=False):
    """one flat list for the compiled part"""
    st=st or stage(); g=g or {}; G=geometry()[j]; l=(g.get("lead_mm") or G["lead_mm"]); d0=g.get("pitch_mm") or G["pitch_circle_mm"]; ef,eb=eta(d0,l,g.get("mu",SCREW_MU)); f=1-M.MAG*max(Tw-20,0)
    Js=.5*7850*PI*(d0/2000)**4*.11; Ipk=(min(st["Ipk"],1e6) if free_torque else min(m["Ipk"],st["Ipk"]))   # free_torque: the motor's own limit lifted, to see the next one
    return np.array([l/1000,m["I20"],Ipk,m["kT"]*f,m["R"]*(1+M.ALPHA*(Tw-20)),m["L"],m["psi"]*f,m["p"],ef,eb,A["mu_pin"]*A["r_eye"],A["T_pre"]+A["T_h"],.5*A["mu_thrust"]*A["d_thrust"],A["c_e"],0. if g.get("no_inertia") else m["J"]+Js,st["Rds"],3/PI*st["t_sw"]*st["f_sw"],st["P_idle"],A["mod"]/math.sqrt(3),st["P_peak_W"],A["needle"],A["needle_pow"],A["weaken"]])
@njit(cache=True)
def cur(t,kT,I20):
    """current for a torque; beyond the sheet's curve it goes on along its last slope of torque per ampere"""
    a=abs(t)/kT/I20
    if a>=.8: return I20*a/.8
    x=a
    for _ in range(8): x=x-(x*(1-.2*x**1.7)-a)/(1-.54*x**1.7)
    return I20*x
@njit(cache=True)
def power(a,s,i,q,V):
    """electrical watts, motor torque, current, copper watts, stage watts, rubbing watts at instant i with share q of the load; first value inf when the voltage or the current is not enough. why: 1 current, 2 voltage, 3 stage power"""
    l,I20,Ip,kT,R,Lh,psi,pp,ef,eb,mu,T0,mt,ce,J,Rds,sw,Pd,md,Pst,nd,npw,fw=s; tj,r,w,wm,am=a[:,i]; ta=tj*q; F=ta/r; F=(ta+np.sign(w)*mu*abs(F))/r; Fs=F*l/2/math.pi; mt=nd*(max(abs(wm)*30/math.pi,300.)/2000)**npw if F>0 and nd>0 else mt; Ts=Fs/ef if F*w>=0 else Fs*eb; dr=np.sign(wm)*(T0+mt*abs(F))+ce*wm; Tm=Ts+dr+J*am; iq=cur(Tm,kT,I20)
    if iq>Ip*1.0005: return np.inf,Tm,iq,0.,0.,0.,1
    g=-1. if Tm*wm<0 else 1.; we=abs(wm)*pp; Vm=md*V; A_=R*R+(we*Lh)**2; b=we*we*Lh*psi; C=(we*Lh*iq)**2+(R*g*iq+we*psi)**2-Vm*Vm; d=0.
    if C>0:
        if fw<=0: return np.inf,Tm,iq,0.,0.,0.,2
        D=b*b-A_*C
        if D<0: return np.inf,Tm,iq,0.,0.,0.,2
        d=(b-math.sqrt(D))/A_
    I2=iq*iq+d*d
    if I2>1.002*Ip*Ip: return np.inf,Tm,iq,0.,0.,0.,2
    Pc=1.5*R*I2; Ps=1.5*Rds*I2+sw*V*math.sqrt(I2)+Pd; Pe=Tm*wm+Pc+Ps
    if Pe>Pst: return np.inf,Tm,iq,Pc,Ps,0.,3
    return Pe,Tm,math.sqrt(I2),Pc,Ps,abs((Ts-Fs)*wm)+abs(dr*wm),0
@njit(cache=True)
def volts(P,V0,R,Vc,Pm): return (V0+math.sqrt(max(V0*V0-4*R*min(P,Pm),0.)))/2 if P<Pm else Vc
@njit(cache=True)
def bus(a,s,i,q,o,V0,R,Vc,Pm):
    """bus voltage at which share q of the load can be fed while others draw o watts, and why not: 0 yes, 1 motor current, 2 voltage, 3 stage power, 4 battery. The motor needs at least the voltage lo; the battery must still give that much at the watts drawn there"""
    z=power(a,s,i,q,V0)
    if not z[0]<np.inf: return Vc,z[6]
    lo,hi=Vc,V0
    if power(a,s,i,q,Vc)[0]<np.inf: hi=Vc
    else:
        for _ in range(12):
            V=(lo+hi)/2
            if power(a,s,i,q,V)[0]<np.inf: hi=V
            else: lo=V
    lo=hi; P=power(a,s,i,q,lo)[0]+o
    if P>Pm*1.0005: return Vc,4
    if volts(P,V0,R,Vc,Pm)<lo-2e-3: return Vc,2
    hi=V0
    for _ in range(12):
        V=(lo+hi)/2
        if volts(power(a,s,i,q,V)[0]+o,V0,R,Vc,Pm)>=V: lo=V
        else: hi=V
    return lo,0
@njit(cache=True)
def give(a,s,i,o,V0,R,Vc,Pm):
    """largest share of the load at instant i while others draw o watts, the bus voltage then, and why it stops (as in bus)"""
    V,y=bus(a,s,i,1.,o,V0,R,Vc,Pm)
    if y==0: return 1.,V,0
    lo,hi,why=0.,1.,y; V=V0
    for k in range(13):
        q=(lo+hi)/2; v,y=bus(a,s,i,q,o,V0,R,Vc,Pm)
        if y==0: lo=q; V=v
        else: hi=q; why=y
    return lo,V,why
@njit(cache=True)
def stride(a,b,sa,sb,V0,R,Vc,Imax,Pb):
    n=101; O=np.zeros((2,n,8)); Vb=np.zeros(n)
    for i in range(n):
        Vf=max(Vc,V0-Imax*R); Pm=Vf*(V0-Vf)/R; p0=power(b,sb,i,0.,V0-2)[0]; p0=min(max(p0,0.),60.) if p0<np.inf else 5.
        qk,V,y=give(a,sa,i,p0+Pb,V0,R,Vf,Pm); z=power(a,sa,i,qk,V); Pk=z[0] if z[0]<np.inf else 0.; O[0,i]=np.array([qk,z[1],z[2],z[3],z[4],z[5],Pk,y])
        qa,V,y=give(b,sb,i,Pk+Pb,V0,R,Vf,Pm); z=power(b,sb,i,qa,V); Pa=z[0] if z[0]<np.inf else 0.; O[1,i]=np.array([qa,z[1],z[2],z[3],z[4],z[5],Pa,y]); Vb[i]=V
    return O,Vb
WIRED=None
def wired():
    """how the motors are connected in the solids: a star ring means star. Which half of the coils is in parallel is not drawn: parallel, or the leg could not walk"""
    return "star-parallel" if any(p["module"]=="kdrive" and p["id"]=="star_ring" for p in leg.parts()) else "delta-parallel"
def run(c,m,charge,Tk,Ta,wiring=None,st=None,gk=None,ga=None,cells=10,strings=1,free_torque=False,peak=1.,pk=None):
    """one stride of one person. c: a case; Tk, Ta: windings. Returns both joints with what they give and why they stop"""
    pp=peak if isinstance(peak,dict) else dict(knee=peak,ankle=peak); w=wiring or wired(); w=w if isinstance(w,dict) else dict(knee=w,ankle=w); B=pk or pack(charge,cells,strings=strings); q={j:demand(c,j,m) for j in("knee","ankle")}; gk,ga=laid('knee',gk),laid('ankle',ga); ra,rb=rows("knee",q["knee"],gk),rows("ankle",q["ankle"],ga)
    O,V=stride(ra,rb,params("knee",M.motor(w["knee"],pp["knee"]),Tk,st,gk,free_torque),params("ankle",M.motor(w["ankle"],pp["ankle"]),Ta,st,ga,free_torque),B["V0"],B["R"],B["Vcut"],B["Imax"],A["P_board"]); o=dict(V=V,T=c["T"])
    for k,(j,rr) in enumerate((("knee",ra),("ankle",rb))):
        ask=q[j]["tj"]; base=ask-rr[0]; gv=base+O[k,:,0]*rr[0]; o[j]=dict(ask=ask,give=gv,deg=q[j]["deg"],w=q[j]["w"],arm=rr[1],wm=rr[3],Tm=O[k,:,1],I=O[k,:,2],Pcu=O[k,:,3],Pst=O[k,:,4],Prub=O[k,:,5],Pe=O[k,:,6],why=O[k,:,7].astype(int),share=O[k,:,0])
    return o
WHY={0:"met",1:"motor torque",2:"voltage",3:"stage power",4:"battery sag"}
def gap(o,j):
    """worst shortfall of one joint"""
    d=np.abs(o[j]["ask"]-o[j]["give"]); i=int(d.argmax()); ask=np.abs(o[j]["ask"]).max(); i=i if d[i]>max(1.,.015*ask) else int(np.abs(o[j]["ask"]).argmax()); return dict(short_Nm=float(d[i]),at_pct=i,asks_Nm=float(o[j]["ask"][i]),gives_Nm=float(o[j]["give"][i]),peak_ask_Nm=float(ask),short_ms=float((d>max(1.,.02*ask)).sum()*o["T"]*10),why=WHY[int(o[j]["why"][i])] if d[i]>max(1.,.015*ask) else "met")
def met(o,joints=("knee","ankle")): return all(gap(o,j)["short_Nm"]<=max(1.,.015*gap(o,j)["peak_ask_Nm"]) for j in joints)
def heaviest(f,joints=("knee","ankle"),lo=20,hi=180):
    """heaviest whole kg for which f(mass) meets the stride. A strong helper spring can beat a light person: then look from the top down"""
    if not met(f(lo),joints):
        lo=next((q for q in range(hi-5,lo,-5) if met(f(q),joints)),None)
        if lo is None: return None
        hi=lo+5
    while hi-lo>1:
        q=(lo+hi)//2; lo,hi=(q,hi) if met(f(q),joints) else (lo,q)
    return lo
def mean(y): return float(np.trapezoid(y)/(len(y)-1))
def still(j,deg,charge=30,T=70.,wiring=None,way=1,g=None,peak=1.):
    """largest joint torque standing still at an angle: motor at its limit, screw pushing"""
    m=M.motor(wiring or wired(),peak); s=params(j,m,T,g=g); r=reach(j,np.asarray(deg,float),g); Tm=min(M.T_of_i(m,min(m["Ipk"],stage()["Ipk"]))*(1-M.MAG*(T-20)),9.); F=(Tm-s[11])/(s[0]/2/PI/s[8]+s[20]*.15**s[21]); return F*r*(1-s[10]/r),F
def validate():
    """the same solver on other people's hardware"""
    C=[]; c=cases(); st=stage(); add=lambda w,o,p,u,s,n:C.append(dict(what=w,ours=round(o,2),measured=p,unit=u,miss_pct=round(100*(o/p-1),1),source=s,note=n))
    m=M.motor("delta-serial"); s=params("knee",m,40.); s[0]=.005; s[20]=0.; s[8],s[9]=eta(12.5,5.); r=np.full(101,35*.005/2/PI)
    for v,k,meas in((.8,"level_0.8",14.7),(1.2,"level_1.25",14.3)):
        q=demand(c[k],"knee",72.5); q["tj"]=q["tj"]*29/q["tj"].max(); n=2*PI/.005; a=np.ascontiguousarray(np.vstack([q["tj"],r,q["w"],q["w"]*r*n,q["ac"]*r*n])); P=[power(a,s,i,1.,29.)[0] for i in range(101)]; P=[x for x in P if x<np.inf]; add(f"knee energy a stride at {v} m/s, same motor, 12 x 5 screw",(sum(P)/len(P)-st["P_idle"])*q["T"],meas,"J",M.UTK,"their ratio changes with load, ours stands at 35; able-bodied moment scaled to their 29 Nm")
    f=s[11]/s[9]*35; add("torque to push the same knee by hand, no power",f,1.1,"Nm",M.UTK,"theirs holds cogging, ours does not")
    C.sort(key=lambda q:-abs(q["miss_pct"])); return C
def walker(g):
    """what the walking person's engine reads (walker/mkleg.mjs): plain numbers on top, both joints below, and where each comes from"""
    import heat as H; m=M.motor(wired()); TR=json.load(open(HERE+"/touch_rule.json")); q=TR["walker_heat"]; sh=H.shape(); w0=lambda ch:pack(ch)["V0"]*A["mod"]/math.sqrt(3)/(m["psi"]*m["p"]); top=12000*PI/30; dj=json.load(open(HERE+"/drivejoints.json")) if os.path.exists(HERE+"/drivejoints.json") else {}; br=(dj.get("knee_capacity") or {}).get("brake_Nm")
    T_=[20,60,80,100,105,110,115,120,125]; J={}
    for j in("knee","ankle"):
        d0,l=g[j]["pitch_circle_mm"],g[j]["lead_mm"]; e=eta(d0,l); p=params(j,m,20.,g=laid(j,None)); J[j]=dict(torque_limit=dict(copper_C=T_,motor_Nm=[round(1.75*(1-M.MAG*(t-20))*H.fade(t),3) for t in T_]),no_load_rad_s={"100 %":round(min(w0(100),top)),"30 %":round(min(w0(30),top)),"10 %":round(min(w0(10),top))},kt_Nm_per_A=m["kT"],ke_Vs_per_rad=round(m["psi"]*m["p"],4),phase_ohm_20C=m["R"],phase_ohm_rise_per_K=M.ALPHA,torque_loss_per_K=M.MAG,inertia_rotor_and_screw_kgm2=round(float(p[14]),8),screw_efficiency_pushing=round(e[0],3),screw_efficiency_pushed=round(e[1],3),friction_motor_Nm=round(A["T_pre"]+A["T_h"],4),friction_motor_Nm_per_rad_s=A["c_e"],friction_eye_Nm_per_N=A["mu_pin"]*A["r_eye"],friction_thrust_Nm_per_N=.5*A["mu_thrust"]*A["d_thrust"],
            heat=dict(winding_J_per_K=round(sh["C"][j+"_winding"],1),can_J_per_K=round(sh["C"][j+"_housing"]),winding_to_can_K_per_W=round(sh["R_winding_"+j],2),can_to_frame_K_per_W=q[j+"_can_to_frame_K_per_W"]),brake_holding_Nm=br if j=="knee" else None)
    c=BASE["ankle"]["parallel_curve"]; k=J["ankle"]; h=k["heat"]
    return dict(torque_peak_Nm=1.75,no_load_rad_s=k["no_load_rad_s"]["30 %"],efficiency=k["screw_efficiency_pushing"],rotor_inertia_kgm2=k["inertia_rotor_and_screw_kgm2"],kt_Nm_per_A=k["kt_Nm_per_A"],ke_Vs_per_rad=k["ke_Vs_per_rad"],phase_ohm=k["phase_ohm_20C"],idle_W=A["P_board"]+2*stage()["P_idle"],ankle_parallel_spring=dict(preload_Nm=c[1][0],k_Nm_per_rad=round((c[1][5]-c[1][0])/math.radians(c[0][5]-c[0][0]),1),free_rad=round(math.radians(c[0][0]),4),curve_deg=c[0],curve_Nm=c[1]),
        **({"brake":dict(on=True,slip_Nm=br,close_s=.050)} if br else {}),heat=dict(winding_J_per_K=h["winding_J_per_K"],can_J_per_K=h["can_J_per_K"],winding_to_can_K_per_W=h["winding_to_can_K_per_W"],frame_to_room_K_per_W=q["frame_to_room_K_per_W"],frame_J_per_K=q["frame_J_per_K"],air_C=H.ROOM,derate_from_C=H.FADE[0],derate_to_C=H.FADE[1],derate_frame_from_C=TR["falls_from_C"],derate_frame_to_C=TR["none_from_C"],derate_frame_from="analysis/leg2/touch_rule.py: the one rule, read at the side frames' sensor, for the guard's 60 C under a hand",touch_limit_guard_C=60.,shape="winding -> can -> one frame shared by both drives, standing for the place of its sensor -> room; "+q["valid"],miss_against_the_full_sum_C=dict(after_20_min=q["miss_at_20_min_C"],after_60_min=q["miss_at_60_min_C"])),joints_from_motor=J,
        push_off_Nm_per_kg=dict(able_bodied=PUSH[0],wearers=PUSH[1]),
        kinds=dict(published="torque peak, kt, ke, phase ohm at 20 C, copper and magnet per degree, rotor inertia (TQ sheet Rev201)",computed="screw efficiency (SKF formula), screw inertia, no-load speed (0.95 of the bus, no field weakening, held to the 12000 rpm mechanical limit), resistances and capacities from the solids, helper spring (its owner), brake torque (drivejoints.py)",assumed="motor and bush friction, 3.6 W boards and 0.5 W a stage, fade 105 to 125 C, brake closing time, potting gaps behind winding to can",measured="nothing: not built"))
def pulls(m=100.):
    """most the screw of the knee drive is pulled with (the knee must be stretched by the motor, or kept from bending back): moment over lever, every case we know, and the published trip, mean and one spread above it. The rotor's own inertia is not in it: drivepull.json, the drives' owner"""
    o={}; g=laid("knee",None); k=json.load(open(HERE+"/drivejoints.json"))["knee_capacity"]
    for n,c in cases().items():
        if "knee" in c: q=demand(c,"knee",m); o[n]=round(float(-(q["tj"]/reach("knee",q["deg"],g)).min()))
    d=json.load(open(ROOT+"/analysis/gait/gait.json"))["cases"]["stumble"]; p=float(-(np.array(d["knee_Nm_per_kg"])*m/reach("knee",np.array(d["knee_deg"]),g)).min()); o["stumble, mean of the published trips"]=round(p); o["stumble, one spread harder"]=round(p*(1+.40/2.10))
    return dict(kg=m,N=o,limit_N=k.get("pull_limit_N"),takes_N=k["pull_N"],kind="computed; the spread is the published one of the push in the same trips (2.10 +- 0.40 Nm/kg), that the pull scatters alike is assumed",source="analysis/leg2/drivejoints.json for limit and strength")
def main():
    g=geometry(); st=stage(); W=wired(); o=dict(made_from=leg.fingerprint(),wiring_in_the_solids=W,stage=st,geometry=g,assumed=A,checked_on_others=validate())
    ek=eta(g["knee"]["pitch_circle_mm"],g["knee"]["lead_mm"]); ea=eta(g["ankle"]["pitch_circle_mm"],g["ankle"]["lead_mm"]); o["screw_efficiency"]=dict(knee_pushing=ek[0],knee_pushed=ek[1],ankle_pushing=ea[0],ankle_pushed=ea[1],kind="computed with SKF's formula, 90 % of theory",source=MISU+" (read by the parent; host refused today)")
    a_=[-6,-2,0,5,10,15,20]; h_,Q=helper_from_discs(a_); o["helper_spring"]=dict(deg=a_,used_Nm=[round(float(v),1) for v in helper(a_,BASE["ankle"])],from_the_drawn_discs_Nm=[round(float(v),1) for v in h_],discs={k:round(float(v),3) for k,v in Q.items()},kind="computed, Almen and Laszlo's formula, steel 206 GPa, rub left out")
    T={}
    for j,A_ in(("knee",np.arange(0,121,5)),("ankle",np.arange(-20,21,2.5))):
        q=[still(j,a) for a in A_]; T[j]=dict(deg=A_.tolist(),arm_mm=[round(float(arm(j,a)[1]),2) for a in A_],ratio=[round(float(2*PI*arm(j,a)[1]/g[j]["lead_mm"]),1) for a in A_],peak_Nm=[round(float(t),1) for t,_ in q],screw_N=round(float(q[0][1]),0),wiring={})
        for w in M.SHEET:
            m=M.motor(w); T[j]["wiring"][w]={}
            for ch in(100,30,10):
                b=pack(ch); V=b["V0"]-15*b["R"]; top_=lambda fw:next((n for n in np.arange(1500,50,-10) if M.Tmax(m,n,V*A["mod"],70.,Imax=st["Ipk"],fw=fw)>=.6),0); w0=top_(bool(A["weaken"])); T[j]["wiring"][w][ch]=dict(motor_rpm_at_0_6_Nm=round(w0*30/PI),same_without_current_against_the_magnets=round(top_(False)*30/PI),joint_deg_s=[round(float(np.degrees(w0*g[j]["lead_mm"]/2/PI/arm(j,a)[1]))) for a in A_[::4]])
    o["knee_pull"]=pulls(); o["travel"]=T; o["travel_note"]="wiring, motor_rpm_at_0_6_Nm and joint_deg_s: fastest at which 0.6 Nm is left, with current against the magnets (weaken = 1). The walker block's no_load_rad_s is another thing: no torque, and no such current. One motor, two figures"; S={}; c=cases()
    for k in[k for k in c if k[0]!="_"]:
        S[k]={}
        for m in MASS:
            z=run(c[k],m,30,70.,70.,W); S[k][m]={j:dict(gap(z,j),rpm=float(np.abs(z[j]["wm"]).max()*30/PI),screw_N=float(np.abs((z[j]["give"]-(helper(z[j]["deg"],BASE["ankle"]) if j=="ankle" else 0))/z[j]["arm"]).max()),I_rms_A=float(np.sqrt(mean(z[j]["I"]**2))),lead_rms_A=float(np.sqrt(mean(z[j]["I"]**2)/2)),copper_W=mean(z[j]["Pcu"]),stage_W=mean(z[j]["Pst"]),rub_W=mean(z[j]["Prub"]),battery_J=mean(z[j]["Pe"])*z["T"]) for j in("knee","ankle")}; S[k][m]["V_min"]=float(z["V"].min())
    o["strides_30pct_70C"]=S; o["weakening_counted"]=bool(A["weaken"]); o["strides_note"]="wiring as in wiring_in_the_solids. I_rms_A: rms over the stride of the AMPLITUDE of the phase current, old name kept until its readers have changed; lead_rms_A: what one lead carries, 1/1.414 of it. The losses are reckoned from the amplitude"; o["walker"]=walker(g); return o
def say(o):
    g=o["geometry"]; print(f"measured on the solids: knee crank {g['knee']['crank_mm']:.1f} mm, ankle {g['ankle']['crank_mm']:.1f}, lead {g['knee']['lead_mm']:g} and {g['ankle']['lead_mm']:g}; motors wired {o['wiring_in_the_solids']}; stage: {o['stage']['from_']}")
    for j in("knee","ankle"): t=o["travel"][j]; k=int(np.argmax(t["peak_Nm"])); print(f"{j}: {t['peak_Nm'][k]:.0f} Nm at most, at {t['deg'][k]:g} deg; {t['peak_Nm'][0]:.0f} at {t['deg'][0]:g}, {t['peak_Nm'][-1]:.0f} at {t['deg'][-1]:g}; ratio {min(t['ratio']):.0f} to {max(t['ratio']):.0f}; screw {t['screw_N']:.0f} N")
    q=o["helper_spring"]; print("helper spring, Nm at",q["deg"],"degrees: used",q["used_Nm"],"; from the drawn discs",q["from_the_drawn_discs_Nm"])
    print("the solver on other people's knees:"); [print(f"  {c['miss_pct']:+6.1f} %  {c['what']}: ours {c['ours']} {c['unit']}, measured {c['measured']}") for c in o["checked_on_others"]]
    print("asked and given at 30 % charge, windings 70 C, delta:"); 
    for k,S in o["strides_30pct_70C"].items(): print(f"  {k:13s}"+"  ".join(f"{m} kg: "+" ".join(f"{j[0]} {S[m][j]['gives_Nm']:.0f}/{S[m][j]['asks_Nm']:.0f}{'' if S[m][j]['why']=='met' else ' '+S[m][j]['why']}" for j in("knee","ankle")) for m in(60,80,100)))
    w=o["walker"]; print("walker block: no-load",{j:q["no_load_rad_s"] for j,q in w["joints_from_motor"].items()},"rad/s; ke",w["ke_Vs_per_rad"],"; heat",w["heat"])
def check():
    bad=[]
    def t(ok,s): print("ok  " if ok else "FAIL",s); bad.append(s) if not ok else None
    F=json.load(open(HERE+"/drive.json")); t(F["made_from"]==leg.fingerprint(),"drive.json is from the solids as they are now")
    p=pulls(); w=p["limit_N"] or p["takes_N"]; a_=max(v for k,v in p["N"].items() if "harder" not in k); t(a_<=w,f"pull on the knee's screw at {p['kg']:g} kg: {a_} N at most, {w} N allowed"+("" if p["limit_N"] else " by the bearing (the program's own limit is not in drivejoints.json yet)"))
    for j,A_ in(("knee",(5,60,115)),("ankle",(-15,0,15))):
        e=max(abs(abs((arm(j,a+.01)[0]-arm(j,a-.01)[0])/np.radians(.02))-arm(j,a)[1]) for a in A_); t(e<.01,f"{j}: lever arm equals change of length by angle, {e:.4f} mm")
    q=still("ankle",0.)[0]; m=M.motor(wired()); f=(1.75*(1-M.MAG*50)-.0295)/(.004/2/PI/eta(geometry()["ankle"]["pitch_circle_mm"],4.)[0]+A["needle"]*.15**A["needle_pow"])*arm("ankle",0.)[1]/1000; t(abs(q/f-1)<.01,f"ankle still, by hand {f:.1f} Nm, by the solver {q:.1f}")
    a_=np.array([-2,0,5,10,15,20.]); h_=helper_from_discs(a_)[0]; t(np.abs(h_-helper(a_,BASE["ankle"])).max()<2.5,"helper spring, its owner's curve against the discs in the mesh (%.1f mm wide): "%helper_from_discs(0.)[1]["De"]+str(np.round(h_,1)))
    # energy: battery = joint work + every loss + change of nothing over a closed stride
    z=run(cases()["level_1.25"],60,100,60.,60.,None,ga=dict(rigid=True))
    for j in("knee","ankle"): d=z[j]; a=mean(d["Pe"]); b=mean(d["give"]*d["w"])+mean(d["Pcu"])+mean(d["Pst"])+mean(d["Prub"]); t(abs(a-b)<.06*mean(np.abs(d["Pe"]))+.1,f"{j}: watts from the battery {a:.2f}, joint work and losses {b:.2f}")
    o=run(cases()["stair_up"],100,30,70.,70.); a=F["strides_30pct_70C"]["stair_up"]["100"]["knee"]["gives_Nm"]; t(abs(gap(o,"knee")["gives_Nm"]-a)<.2,f"stairs, 100 kg: knee gives {a:.1f} Nm as stored"); return bad
if __name__=="__main__":
    if "--check" in sys.argv: sys.exit(bool(check()))
    o=main(); json.dump(o,open(HERE+"/drive.json","w"),indent=1,default=float); say(o)
