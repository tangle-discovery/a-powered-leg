"""python making/recount/4.py [FOLDER]     the heaviest wearer for an unbroken hour on the level (numbers 4 and 5) and what the knee then still gives on stairs (number 6)
Route: one balance of the whole leg. All heat = what leaves the battery less the work done on ground and body (walk.py). It warms one lump, which loses heat to the fans' air and through covers, cloth and wind; the wind's film is the one measured on the lower legs of a heated manikin (de Dear 1997: 13 W/m2K times the root of the speed in m/s, both feet standing). On top of the lump each motor and the battery stand warmer by their own heat over their own way out, from drawn faces and handbook films.
400 draws inside believable ranges give the spread. No figure of our own network was opened."""
import sys; from walk import *
LIM=dict(winding=125.,cell=60.)       # C. Motor: maker's highest for the stator, https://www.tq-group.com/filedownloads/files/products/robodrive/data-sheets/en/DRVA_DB_Servo-Kits_ILM_EN_Rev0414_Web.pdf . Cell: -40 to 60 C on discharge, a shop's extract of the P26A's sheet
USE=dict(lo=.80,mid=.89,hi=.95); EB=10*2.6*3.6*3600
V=1.25
#            low  mid  high
RANGE=dict(skin=(.13,.148,.165),      # m2, covers, guards and boots seen from outside, ankle to knee
 h_in=(9,15,25),                      # W/m2K frame to outer skin over 4 mm of moving air and the seams
 h_gap=(8,10,13),                     # skin to the air under the trouser leg, film and radiation
 cloth=(.015,.025,.04),pump=(.5,2.,4.),    # m2K/W trouser cloth; litres a second the walking pumps in and out at the hem
 wind=(.75,1.,1.2),air=(.77,.99,1.22),ua=(.9,1.4,2.2),   # factor on the manikin's film; l/s through the leg (number 8); W/K from frames and drives to that air
 top=(.05,.1,.2),C=(3400,4000,4700),  # W/K up into the thigh and down into the foot; J/K of the warm part
 Rw=(.7,1.,1.5),Rk=(.2,.3,.5),Ra=(.45,.7,1.),   # K/W winding to housing; knee's housing to the frame (two greased discs and journals); ankle's housing to frame and air (two pins, fins)
 cellR=(.18,.24,.32),Gb=(.25,.40,.60),near=(.45,.6,.8),  # ohm of the pack; W/K out of the pack; how much of the frame's rise the pack's surroundings share
 use=(.80,.89,.95),need=(.85,1.,1.1),eta=(.87,.9,.93),drag=(.01,.02,.035),fe=(4.,8.,14.),other=(6.,9.6,12.))
def tri(r,rng): return {k:rng.triangular(a,m,b) for k,(a,m,b) in r.items()}
MID={k:v[1] for k,v in RANGE.items()}
KG=np.arange(50.,141.,10.)
def table(kind,gains=(1.,)):
    """heat parts on a grid of weights, at winding 100 C and magnets 80 C; scaled afterwards"""
    return [need(kind,k)[0] for k in KG]
def pick(tab,kg,key): return float(np.interp(kg,KG,[t[key] for t in tab]))
def hour(kg,room,trousers,q,tab,secs=3600.):
    kg_=kg*q["need"]; g=lambda k:pick(tab,kg_,k); T=tab[0]["T"]; Twa=Twk=100.; el=0
    for _ in range(25):
        cuA=g("a_cu")*(1+.00393*(Twa-20))/(1+.00393*80); cuK=g("k_cu")*(1+.00393*(Twk-20))/(1+.00393*80)
        frA=(g("a_friction"))*((1-q["eta"])/.1*.7+q["drag"]/.02*.3); frK=g("k_friction")*((1-q["eta"])/.1*.4+q["drag"]/.02*.6); feA,feK=g("a_fe")*q["fe"]/8,g("k_fe")*q["fe"]/8
        heat=cuA+cuK+frA+frK+feA+feK+g("a_inv")+g("k_inv")+q["other"]; el=heat+g("a_mech")+g("k_mech"); I2=2.8*(el/36)**2; qb=I2*q["cellR"]; heat+=qb
        c=1.146*1.007*q["air"]; Ga=c*(1-np.exp(-q["ua"]/c)); film=13.*V**.5*q["wind"]+5.
        if trousers: Gs=q["skin"]/(1/q["h_in"]+1/q["h_gap"]); Gr=1.3*q["skin"]/(q["cloth"]+1/film)+1.15*q["pump"]
        else: Gs=q["skin"]/(1/q["h_in"]+1/film); Gr=1e9; Ga*=.92
        inner=Ga+Gs; G=1/(1/inner+1/Gr)+q["top"]; f=1-np.exp(-secs*G/q["C"]); rise=heat/G*f; around=room+rise*(inner/Gr if trousers else 0)/(1+(inner/Gr if trousers else 0))
        frame=room+rise; hA=frame+q["Ra"]*(cuA+feA+.5*frA); hK=frame+q["Rk"]*(cuK+feK+.5*frK); Twa=hA+q["Rw"]*cuA; Twk=hK+q["Rw"]*cuK
        Twa,Twk=min(Twa,400),min(Twk,400)
    cell=around+(frame-around)*q["near"]+qb/q["Gb"]*(1-np.exp(-secs*q["Gb"]/430)); skin=around+(frame-around)*q["h_in"]/(q["h_in"]+(q["h_gap"] if trousers else film))
    return dict(frame=frame,around=around,skin=skin,ankle_winding=Twa,knee_winding=Twk,knee_housing=hK,cell=cell,hours=EB*q["use"]/el/3600,heat_W=heat,battery_W=el,W_per_K=G,done=f)
def worst(h): 
    m={"ankle motor's winding":(LIM["winding"]-h["ankle_winding"])/60,"knee motor's winding":(LIM["winding"]-h["knee_winding"])/60,"battery's cells too warm":(LIM["cell"]-h["cell"])/30,"battery empty":h["hours"]-1}
    k=min(m,key=m.get); return m[k],k
def heaviest(room,tr,q,tab):
    a,b=40.,140.
    for _ in range(24): c=(a+b)/2; a,b=(c,b) if worst(hour(c,room,tr,q,tab))[0]>0 else (a,c)
    return a,worst(hour(a+.05,room,tr,q,tab))[1]
def stairs(kg,room,tr,q,tab,up,minutes):
    """share of the knee push a climb asks for that the winding allows, MINUTES of climbing after the hour"""
    h=hour(kg,room,tr,q,tab); s=1.
    g=lambda k:pick(up,kg*q["need"],k); magnet=1-.0011*(h["knee_housing"]+10-22); have=1.75*2*np.pi/.004*q["eta"]*.0539*magnet; asked=1.22*kg*q["need"]; peak=min(1.,have/asked)
    base=h["frame"]; tau=35*.39*q["Rw"]*1.6      # s: about 35 g of copper and the teeth near it
    for x in np.linspace(1.,.2,161):
        cu=g("k_cu")*x**2.2*(1+.00393*105)/(1+.00393*80); wh=q["Rk"]*(cu+g("k_fe")+.5*g("k_friction")*x); T=base+minutes*60*max(0,(g("k_cu")*x**2.2+g("a_cu")*.9)*.55/q["C"])+wh+q["Rw"]*cu
        T0=h["knee_winding"]; T=T0+(T-T0)*(1-np.exp(-minutes*60/(tau+60)))
        if T<=LIM["winding"]: s=x; break
    else: s=.2
    return min(peak,s),peak,h
if __name__=="__main__":
    lev=table("level"); up=table("up"); rng=np.random.default_rng(7); draws=[tri(RANGE,rng) for _ in range(400)]
    for num,room,tr,nm in((4,30.,True,"The heaviest wearer for an unbroken hour on the level at 30 C in long trousers"),(5,20.,False,"The same at 20 C in shorts")):
        m,l=heaviest(room,tr,MID,lev); D=[heaviest(room,tr,q,lev) for q in draws]; W=np.array([d[0] for d in D]); L=[d[1] for d in D]
        save(num,dict(name=nm,unit="kg",theirs=round(float(np.median(W))),low=round(float(np.quantile(W,.1))),high=round(float(np.quantile(W,.9))),with_middle_figures=round(m),what_ends_it=l,what_ends_it_in_percent_of_draws={k:round(100*L.count(k)/len(L)) for k in sorted(set(L),key=L.count,reverse=True)},
          after_the_hour={str(kg):{k:round(float(v),2) for k,v in hour(kg,room,tr,MID,lev).items()} for kg in(60,80,100)},would_worry_me_percent=20,not_counted="how hot a hand may find the covers; see skin"))
    o={}
    for kg in(80,100):
        for mi in(1,10):
            a=stairs(kg,30.,True,MID,lev,up,mi); S=np.array([stairs(kg,30.,True,q,lev,up,mi)[0] for q in draws[:150]]); o[f"{kg} kg, {mi} min of climbing"]=dict(theirs=round(100*float(np.median(S))),low=round(100*float(np.quantile(S,.1))),high=round(100*float(np.quantile(S,.9))),cold_motor_would_reach=round(100*a[1]))
    save(6,dict(name="Share of the push he asks for on stairs that the knee still gives after that hour",unit="%",**o,asked_Nm_per_kg=1.22,after="an hour on the level at 30 C in long trousers",would_worry_me_percent=20))
