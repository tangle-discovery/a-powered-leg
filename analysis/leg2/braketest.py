"""python analysis/leg2/braketest.py      the knee's brake: how hard must the test at switch-on push, how fast does the lining wear, what sets the holding gap. A few seconds; writes braketest.json
Motor and brake sit on one shaft, so motor torque arrives at the disc undiminished. The stumble comes from drivejoints.py (2.1 Nm per kg at 32 degrees of bend, screw lead 4).
ASSUMED: friction of the lining .35, spring force 55 N each, efficiency of the driven-back screw .9. PUBLISHED: the wear below. Nothing was built, no lining was rubbed."""
import json,os,sys
from math import *
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import drivejoints as D, brakeparts as B
_,ok,W=D.knee(); need=ok["asked_brake_Nm"]; hold=ok["brake_Nm"]; G=json.load(open(H+"/shorted.json")); M=G["magnets"]["rows"]
stairs=need*W["push_stairs"]/W["push_stumble"]; kg=lambda m:need*m/100
# ---- 1. the test
A=[(42.,1.75),(73.,2.72)]; amp=lambda T:A[0][0]+(T-A[0][1])*(A[1][0]-A[0][0])/(A[1][1]-A[0][1]); SAFE=1.1            # our drawn motor with its magnets at 100 C; the maker's sheet ends at 1.75 Nm
test={m:round(SAFE*kg(m),2) for m in(60,75,100)}; T=test[100]; I=amp(T); w56=G["copper"]["W_at_56A"]; heat=w56*(I/56)**2; ramp,stay=.1,.05; K=heat*(ramp/3+stay)/33
hexg=degrees(atan((7.24-7.15)/(7.15*tan(pi/6))))*2; key=degrees((2.0-1.95)/4.7); guide=degrees((2.15-2.0)*2/22.2); play=hexg+key+guide
low=lambda t:round(t/hold*.35,3)
out=dict(about=__doc__.split("\n")[0],asked=dict(stumble_100kg_Nm=need,per_kg_Nm=round(need/100,4),stairs_100kg_Nm=round(stairs,2)),brake_new_Nm=hold,margin_new=round(hold/need,2),
 test_at_1_5=dict(proves="stairs up to %.0f kg, a stumble only up to %.0f kg"%(1.5/stairs*100,1.5/need*100),blind="a lining with friction between %.2f and %.2f passes at 1.5 Nm and slips in the stumble of 100 kg"%(low(1.5),low(need)),half_brake="a brake held half open keeps %.2f Nm: it passes 1.5 and slips at %.2f"%(hold/2,need)),
 test_wanted=dict(rule="the test pushes %.1f times what this wearer's stumble asks: %.4f Nm for each kg"%(SAFE,SAFE*need/100),Nm=test,refuse="the shaft turns 15 degrees before the torque is reached: brake shut, red light, no walking",spare_of_a_new_brake=round(hold/T,2),refuses_when_friction_below=low(T)),
 can_the_motor=dict(torque_Nm=T,amps=round(I),why="our drawn motor, magnets at 100 C: 1.75 Nm at 42 A, 2.72 at 73 A; the maker's sheet ends at 1.75 Nm, so the first motor must be measured",share_of_magnet_past_the_bend_pct=M[2]["share_of_magnet_past_the_bend_pct"],copper_K=round(K,1),copper_W=round(heat),stage="100 ms at 73 A from 60 C end at 86.9 C (electric.json)",glue_and_taper="rotor's weakest joint carries %.0f Nm"%min(j["takes"] for j in D.knee()[0] if j["chain"]=="rotor torque")),
 play=dict(degrees=round(play,1),of="hexagon %.1f, key %.1f, armature on its spacers %.1f; both ways together"%(hexg,key,guide),then="15 degrees tell a slip from play"),
 cannot="static friction is tested, on a cold disc. Sliding, hot linings fall to .22 to .27 (measured on car pads, link under wear); at .25 this brake holds %.2f Nm, %s the 100 kg stumble. The test shows that it holds, not how it slows a disc that already slides"%(hold*.25/.35,"below" if hold*.25/.35<need else "above"))
# ---- 2. wear
MU0=B.MU0; A1,A2,kA,n,Rc20,FE,rate_=B.A1,B.A2,B.kA,B.TURNS,B.OHM,B.FULL,B.RATE      # poles, armature, coil and springs: brakeparts.py
Fsp=lambda lift,worn=0.: 330.+rate_*(lift-worn); holdA=lambda g,F: (2*MU0*F/kA)**.5*g*1e-3*kA/MU0/n
SRC="https://pmc.ncbi.nlm.nih.gov/articles/PMC8509441"; a,b=D.KNEE["disc"]; face=pi*(b*b-a*a)-8*8*1.2; Fs=330.; p=Fs/face
rate=9e-3/(.25*2.*26e3)*1e3                                                                          # mm3 per J: pad 9 um/s at 26 m/s, 2 MPa, friction .25 (hard stop of a car pad, 205 C at the face)
J=(.9+.085)*1e-5; wk=max(abs(x) for x in D.G["level_1.6"]["knee_rad_per_s"])*D.karm(0)/4*2*pi; stop=.5*J*wk**2; fall=100*9.81*.25; slip=hold*radians(15)
allow=.15*face; first=next(w/1000 for w in range(400) if holdA(.3+w/1000,Fsp(0.,w/1000))>8); day=10*stop+2*slip
out["wear"]=dict(source=SRC,rate_mm3_per_J=round(rate,6),rate_is="a car pad in one hard stop from 26 m/s: 9 um/s at 2 MPa, friction .25. In the gentle run-in of the same test the wear was too small to measure, so ours is far less",makers="no brake maker's sheet could be opened: hosts blocked, asked for in the list of wanted hosts",
 lining_face_mm2=round(face),pressure_MPa=round(p,2),J=dict(one_closing_at_the_fastest_swing=round(stop,2),a_failed_test_15_degrees=round(slip,2),body_of_100kg_sinking_250mm_on_a_slipping_brake=round(fall)),
 um_per=dict(closing=round(stop*rate/face*1000,4),such_a_fall=round(fall*rate/face*1000,2)),
 gap_grows_by_um_in_ten_years=round(3650*day*rate/face*1000,1),counted="ten closings a day at the fastest swing and two failed tests, every day: more than will happen",
 what_goes_first="the release has .15 mm of play. But the magnet must pull over the drawn .30 plus the wear: at 8 A it still beats the springs, tired by then, over %.2f mm, so after %.2f mm of wear the brake no longer opens. That fault is seen: the knee stays stiff, the leg does not start. The silent one, held half open, comes %s, at .15: too close to rely on, the test at switch-on must find it"%(.3+first,first,'later' if first<.15 else 'first'),
 falls_until_then=round(first*face/(fall*rate)))
# ---- 3. springs, holding gap, and the time it takes to close
def close(gap=.05,worn=0.,T=20,clamp=None,eddy=True,I0=2.1):
    """ms from switching off until the disc carries (starts, half, nine tenths) of its torque. Flux in the iron, current in coil and, as one turn, in the solid iron; the plate as a mass"""
    R=Rc20*(1+.0039*(T-20)); V=clamp or .7; Ge=.03/(8*pi*1.3e-7) if eddy else 1e-9; air=.25+worn+.05-gap; x=0.; v=0.; t=0.; dt=5e-6; phi=min(FE,n*I0/(gap*1e-3*kA/MU0)); m=B.MASS; got={}; full=Fsp(0.,worn)
    while t<.5:
        g=gap+x; rel=g*1e-3*kA/MU0; I=(phi*rel-Ge*V/n)/(n+Ge*R/n)
        dphi=-(R*I+V)/n if I>0 else -phi*rel/Ge if Ge>1e-6 else -phi/dt
        phi=max(0.,phi+dphi*dt); F=phi**2/2/MU0*kA; S=Fsp(air-x,worn)
        if x<air: v=max(0.,v+(S-F)/m*dt) if x>0 or S>F else 0.; x=min(air,x+v*dt*1000); q=0.
        else: q=(S-F)/full
        if x>0: got.setdefault("moves",round(t*1000,1))
        if q>0: got.setdefault("touches",round(t*1000,1))
        if q>=.5: got.setdefault("half",round(t*1000,1))
        if q>=.9: got["nine_tenths"]=round(t*1000,1); return got
        t+=dt
    return got
q=250*22**2/(16*pi*210000*B.PLATE**3/(12*(1-.09))); lift=lambda g:.30-g
C={"diode only, coil 20 C, gap .05":close(),"diode only, coil 80 C, gap .05":close(T=80),"diode only, coil 20 C, gap .03 (shim squeezed or part missing)":close(.03),"diode only, coil 20 C, gap .05, lining worn .15":close(worn=.15),"diode only, no currents in the iron":close(eddy=False),"fast: coil discharged against 60 V, gap .05":close(clamp=60.),"fast, gap .03":close(.03,clamp=60.),"fast, lining worn .15":close(clamp=60.,worn=.15)}
slow=max(v["nine_tenths"] for k_,v in C.items() if k_.startswith("diode")); fast=max(v["nine_tenths"] for k_,v in C.items() if k_.startswith("fast"))
out["closing"]=dict(count_with_ms=50,why_50="twice the slowest sum, for what it leaves out; nothing measured. 75 has no source",about="ms from the moment the coil's transistor opens; moves: the plate leaves the magnet, touches: it meets the disc, then half and nine tenths of the torque",rows=C,range_ms=[min(v["nine_tenths"] for v in C.values()),slow],slow_end="only a plain diode across the coil, cold coil, small gap",with_fast_discharge_ms=fast,
 source="own sum: coil 80 turns and .47 ohm, wire as heat.py has it, springs and gaps as drawn, iron full at 1.6 T and currents in the solid iron as one turn of 30 mm length and 1.3e-7 ohm m (assumed). Makers' sheets blocked; none opened",left_out="time until the board notices the fault, iron's own resistance to the field and what stays in it, bounce of the plate, how the lining's friction builds up")
W15=330.-rate_*.15; out["springs"]=dict(N_per_mm=round(rate_),on_a_new_lining_N=330,held_open_N=round(Fsp(.25)),worn_15_N=round(W15),brake_worn_15_Nm=round(hold*W15/330,2),margin_worn_15=round(hold*W15/330/need,2))
out["gap"]=dict(set_by="kdrive/brake_shim: brass .05 on the inner pole, r 5.6 to 12.7, glued with a trace. Before, nothing in the drawing set it",why_brass="iron on iron would stick by what is left of the field and close late; brass does not carry it",iron=dict(armature_mm=B.PLATE,flux_needed_uWb=round((2*MU0*Fsp(.25)/kA)**.5*1e6),T_in_armature=round((2*MU0*Fsp(.25)/kA)**.5/B.NECK*1e6,2),note="until 24 December 2026 the plate was 2.6 thick and the springs pushed 421 N when open: 2.27 T in it, more than its iron carries. By this sum the brake would not have stayed open"),armature_bends_mm=round(q,3),release="12 degrees of the lever lift .24, the shim leaves .25",
 rows=[dict(gap_mm=g,springs_N=round(Fsp(lift(g))),A_to_hold=round(holdA(g,Fsp(lift(g))),2),force_at_2_1_A=round(min(FE,n*2.1/(g*1e-3*kA/MU0))**2/2/MU0*kA)) for g in(.05,.08,.1,.15)],rule="the springs push harder when held open, and at .05 the iron is full, so 2.1 A hold with little to spare; at .10 they do not hold")
# ---- 5. pull-in, and a seat brake that opens forty times an hour
def pull(worn=0.,T=20,V=41.5,I=8.):
    """ms from switching on until the plate lies on the shim; bus voltage until the current is reached, then held"""
    R=Rc20*(1+.0039*(T-20)); Ge=.03/(8*pi*1.3e-7); g=.30+worn; phi=0.; v=0.; t=0.; dt=5e-6
    while t<.3:
        rel=g*1e-3*kA/MU0; need_=phi*rel; Ic=(need_+Ge*V/n)/(n+Ge*R/n)                                 # coil on the bus, iron's own current against it
        if Ic>I: Ic=I
        dphi=(n*Ic-need_)/Ge; phi=min(FE*1.06,phi+dphi*dt); F=phi**2/2/MU0*kA; S=Fsp(.30+worn-g,worn)
        if F>S or g<.30+worn: v=max(0.,v+(F-S)/B.MASS*dt); g=g-v*dt*1000
        if g<=.05: return round(t*1000,1)
        t+=dt
    return None
rate20=20*pi/180/D.karm(107)*0+20*pi/180*D.karm(90)/4*2*pi; e20=.5*J*rate20**2; n10=B.CLOSINGS
out["often"]=dict(pull_in=dict(volts=41.5,amps=8,rows={k:pull(*q) for k,q in (("new lining, coil 20 C",(0.,20)),("new lining, coil 80 C",(0.,80)),("lining worn .10",(.10,20)),("lining worn .14",(.14,20)))},amps_that_just_pull={"new":round(holdA(.30,Fsp(0.)),1),"worn .10":round(holdA(.40,Fsp(0.,.10)),1),"worn .14":round(holdA(.44,Fsp(0.,.14)),1)},coil_ohm={"20 C":round(Rc20,2),"80 C":round(Rc20*1.234,2)},coil_mH={"plate off, .30":round(n*n/(.3e-3*kA/MU0)*1000,2),"plate on, .05, iron not full":round(n*n/(.05e-3*kA/MU0)*1000,2)},coil_W_at_8A=round(64*Rc20)),
 seated=dict(closings=n10,counted="160 in a day of eight sitting hours, ten years (states.json: the brake closes after 30 s of rest); the plate closes on a shank that turns at 20 degrees a second at the most",J_each=round(e20,5),wear_um=round(n10*e20*rate/face*1000,2),springs={k:dict(B.spring(q),safety_if_shot_peened=B.spring(q,True)["safety"]) for k,q in(("outer",B.OUT),("inner",B.IN))},spring_limits="Zimmerli's figures as textbooks give them, from memory, not opened: 241 about 379 MPa plain, 398 about 534 shot-peened; wire of 2000 MPa, .67 of it in shear; for closings without number. Peening is not counted on",missing={k:dict(brake_Nm=round(hold*(1-f/6),2),margin_100kg=round(hold*(1-f/6)/need,2),enough_for_kg=round(hold*(1-f/6)/need*100),A_that_just_pull=round(holdA(.30,330.*(1-f/6)),2)) for k,f in(("none",0.),("one inner",B.IN["share"]),("one outer",B.OUT["share"]),("one nest",1.),("two nests",2.))},not_counted="knocking of hexagon, key and armature in their play: no number"))
json.dump(out,open(H+"/braketest.json","w"),indent=1); print(json.dumps(out,indent=1))
