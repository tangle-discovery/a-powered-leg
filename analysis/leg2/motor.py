"""The motor and its heat, checked on other people's measurements before anything here uses them.
python motor.py            motor.json: every check, worst miss first
python motor.py --check    the stored file still holds
Motor: TQ ILM50x14, data sheet Rev201. Everything below is SI; currents are phase current amplitudes, resistances are per phase of the star that behaves the same."""
import sys,json,os
import numpy as np
from numba import njit
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(os.path.dirname(HERE))
TQ="https://www.tq-group.com/filedownloads/files/products/robodrive/extended_data-sheets/DRVA_DB-ILM-Kits_ILM50x14_Rev201.pdf"
LEE="https://par.nsf.gov/servlets/purl/10297861"; OSL="https://pmc.ncbi.nlm.nih.gov/articles/PMC7581510/"; UTK="https://pmc.ncbi.nlm.nih.gov/articles/PMC13015942/"
SHEET={"star-serial":dict(kT=.103,RTT=.770,LTT=850e-6,Ir=5.3),"delta-serial":dict(kT=.059,RTT=.257,LTT=283e-6,Ir=9.2),"star-parallel":dict(kT=.052,RTT=.193,LTT=213e-6,Ir=10.6),"delta-parallel":dict(kT=.030,RTT=.064,LTT=71e-6,Ir=18.4)}   # published, page 2
COMMON=dict(pairs=10,J=.090e-4,T_peak=1.75,T_rated=.54,P_rated=16.0,kM=.136,eff_max=.87,g=135.)                                   # published, page 1. The peak is where torque is 20 % under the straight line
PLOT={"star-parallel":((4200,1.75),(6000,1.04),(7030,.54)),"delta-parallel":((7600,1.75),(10000,1.21),(12400,.54))}                       # torque against speed at 48 V, 22 C, pages 5 and 6: read by eye from the plots
PLOT_I=((28.,.81),(48.,1.29),(62.,1.57),(73.5,1.75))                                                                                      # torque against current, delta-parallel, page 6: read by eye
ALPHA=.00393                                                                                                                             # copper, per K at 20 C: handbook
MAG=.0011                                                                                                                                # magnet strength lost per K: published range .0009 to .00125, US patent 10115506 (read by the parent)
SAT=1.7                                                                                                                                  # how the 20 % grows with current, fitted to PLOT_I below
def motor(wiring="delta-parallel",peak=1.):
    """numbers the solver needs. peak: share of the sheet's peak current allowed"""
    s=SHEET[wiring]; return dict(wiring=wiring,kT=s["kT"],R=s["RTT"]/2,L=s["LTT"]/2,p=COMMON["pairs"],J=COMMON["J"],psi=s["kT"]/1.5/COMMON["pairs"],I20=COMMON["T_peak"]/.8/s["kT"],Ipk=COMMON["T_peak"]/.8/s["kT"]*peak)
def T_of_i(m,i): a=np.abs(i)/m["I20"]; return m["kT"]*i*(1-.2*a**SAT)
def i_of_T(m,T):
    x=np.linspace(0,1.2*m["I20"],1500); return np.sign(T)*np.interp(np.abs(T),T_of_i(m,x),x)
def Tmax(m,w,V,T=22.,Imax=None,fw=True):
    """largest motoring torque [Nm] at speed w [rad/s] on a bus of V volts, winding at T; searched over the two currents"""
    I=min(m["Ipk"],Imax or 1e9); f=1-MAG*max(T-20,0); R=m["R"]*(1+ALPHA*(T-20)); id=-np.linspace(0,I,200) if fw else np.zeros(1); iq=np.linspace(0,I,900); D,Q=np.meshgrid(id,iq,indexing="ij"); we=abs(w)*m["p"]
    ok=(D*D+Q*Q<=I*I*1.0001)&((R*D-we*m["L"]*Q)**2+(R*Q+we*m["L"]*D+we*m["psi"]*f)**2<=V*V/3); return float((T_of_i(m,Q)*f)[ok].max()) if ok.any() else 0.
# ---------------------------------------------------------------- free convection and radiation: what our own films rest on
def film(L_,dT,T_C=60.,kind="plate",eps=.8,Ta=25.):
    """W/m2K of still air on a wall and of radiation. Churchill and Chu's fits, vertical plate (L_ high) or lying cylinder (L_ across): textbook forms, checked below"""
    Tm=(T_C+Ta)/2+273.15; nu=1.58e-5*(Tm/300)**1.75; k=.0263*(Tm/300)**.85; Pr=.707; Ra=9.81/Tm*max(dT,.1)*L_**3/nu**2*Pr
    Nu=(.825+.387*Ra**(1/6)/(1+(.492/Pr)**(9/16))**(8/27))**2 if kind=="plate" else (.6+.387*Ra**(1/6)/(1+(.559/Pr)**(9/16))**(8/27))**2
    a,b=T_C+273.15,Ta+273.15; return Nu*k/L_,eps*5.67e-8*(a*a+b*b)*(a+b)
def two_nodes(P20,Rwh,Rha,Cw,Ch,t,Ta=25.,T0=None,dt=.5,lim=None):
    """winding and housing after t seconds of a loss P20 (at 20 C, growing with the copper's resistance)"""
    Tw=Th=Ta if T0 is None else T0; s=0.
    while s<t:
        q=P20*(1+ALPHA*(Tw-20)); f=(Tw-Th)/Rwh; Tw+=dt*(q-f)/Cw; Th+=dt*(f-(Th-Ta)/Rha)/Ch; s+=dt
        if lim and Tw>=lim: return s,Tw,Th
    return s,Tw,Th
def board_fit(V=36.):
    """the drive board's loss at a phase current: the maker's published fit for this board at 36 V and 20 kHz, and ours with the factor 1.45 its owner rates it with; and at the knee's mean current on the level, 4.7 A"""
    import math,drive as D
    st=D.stage(); ours=lambda I:1.45*(1.5*st["Rds"]*I*I+3/math.pi*st["t_sw"]*st["f_sw"]*V*I+st["P_idle"]); fit=lambda I:1.55+.088*I+.016*I*I; return dict(A=[4.7,5,10,15],makers_fit_W=[round(fit(i),1) for i in(4.7,5,10,15)],ours_W=[round(ours(i),1) for i in(4.7,5,10,15)],source="https://github.com/mjbots/moteus/blob/main/docs/mpat.html")
def main():
    C=[]
    def add(what,got,said,unit,kind,source,note=""): C.append(dict(what=what,ours=round(float(got),4),published=said,unit=unit,miss_pct=round(100*(float(got)/said-1),1),kind=kind,source=source,note=note))
    # --- the motor, from its sheet
    ss=SHEET["star-serial"]; add("motor constant",ss["kT"]/np.sqrt(1.5*ss["RTT"]/2),COMMON["kM"],"Nm/sqrt W","published",TQ,"from the sheet's own torque constant and resistance"); add("copper loss at 0.54 Nm, 20 C",1.5*ss["RTT"]/2*ss["Ir"]**2,COMMON["P_rated"],"W","published",TQ)
    for w,P in PLOT.items():
        for r,T in P: add(f"torque at {r} rpm, 48 V, {w}",Tmax(motor(w),r*np.pi/30,48.,fw=False),T,"Nm","published",TQ,"plot read by eye; field weakening off, as the plot falls to nothing at no-load speed")
    for i,T in PLOT_I: add(f"torque at {i} A, delta-parallel",T_of_i(motor(),i),T,"Nm","published",TQ,"plot read by eye; the one shape number (1.7) was fitted to these four")
    # --- measured on motors
    R=.186; kt=.141; add("torque constant against back-EMF constant, U8 motor",kt,.137,"Nm/A","measured",LEE,"our model takes the two as equal; they measured this far apart")
    # Dephy / T-motor heated by 8 A through two leads for over an hour: predicted from size and weight only
    def steady(D,W,Rwh,area_extra=0.,I=8.,Ta=25.,eps=.8):
        A=np.pi/2*D*D+np.pi*D*W+area_extra; Th=70.
        for _ in range(60):
            hp,hr=film(D,Th-Ta,Th,"plate",eps,Ta); G=(hp+hr)*A; P=I*I*R*(1+ALPHA*(Tw-20)) if _ else I*I*R*1.2; Tw=Th+P*Rwh; Th=.5*Th+.5*(Ta+P/G); 
        return Tw,Th,1/G
    Tw,Th,Rh=steady(.087,.026,.5); add("U8 motor bare, winding after an hour at 8 A",Tw-25,102.7-25,"K above the room","measured",LEE,f"housing to air predicted from its size alone: {Rh:.2f} K/W, they fitted 4.2; winding to housing 0.5 is theirs")
    Tw2,Th2,Rh2=steady(.087,.017,1.1); add("U8 motor in Dephy's housing, winding",Tw2-25,96.9-25,"K above the room","measured",LEE,f"predicted {Rh2:.2f} K/W from the 87 x 17 mm disc alone, they fitted 3.5: their aluminium carries heat into parts we do not know")
    # OSL: heating up with the fitted resistances, a test of the two-node form and of the heat stores from weight
    Cw,Ch=.23*.45*420.,.23*.55*550.+.15*900.                                   # copper and stator iron about 45 % of the motor's 230 g; the rest and 150 g of aluminium round it: assumed split
    loss=lambda I:(.14*I/.265)**2                                                 # their torque constant and motor constant, table 1: current is the q-axis current
    for I,tm in((10.,513.),(30.,17.)):
        s,_,_=two_nodes(loss(I),1.2,2.7,Cw,Ch,4000.,lim=125.,dt=.05); add(f"Open Source Leg, seconds from cold to 125 C at {I:.0f} A",s,tm,"s","published, their simulation fitted to their test",OSL,"their 3.9 K/W from winding to air, split by the 19 K they measured between winding and housing; heat stores from our own weighing")
    P=64*R*(1+ALPHA*(83-20)); add("Open Source Leg, winding to housing",(83-64)/P,1.1,"K/W","measured",LEE,"19 K between winding and housing with the plate on, against the 1.1 fitted on the same motor by the same laboratory")
    # --- same motor as ours in somebody's knee
    n=35*1.57; add("same motor in a ball screw knee: torque the motor must have given on the stair",COMMON["T_peak"]*n*.9,115.,"Nm at the knee","measured",UTK,"ratio at most 35, raised 57 % by the load; our motor stops at the sheet's peak of 1.75 Nm. Theirs gave more, or the handrail and the body's own weight are in the 115")
    # --- energy: the same knee, walking
    C.sort(key=lambda q:-abs(q["miss_pct"])); return dict(board_fit=board_fit(),checks=C,worst=C[0]["what"],motor_g=COMMON["g"])
if __name__=="__main__":
    o=main()
    if "--check" in sys.argv:
        F=json.load(open(HERE+"/motor.json")); bad=[a["what"] for a,b in zip(o["checks"],F["checks"]) if a["what"]!=b["what"] or abs(a["ours"]-b["ours"])>1e-3*abs(b["ours"])]; print("FAIL" if bad else "ok  ","motor and heat checks as stored",bad); sys.exit(bool(bad))
    json.dump(o,open(HERE+"/motor.json","w"),indent=1); print("motor and heat against others, worst miss first"); [print(f"  {c['miss_pct']:+6.1f} %  {c['what']}: ours {c['ours']:g}, {c['kind'].split(',')[0]} {c['published']:g} {c['unit']}") for c in o["checks"]]
