"""python analysis/leg2/bearing_edge.py : the small ball bearing that takes the pull in the knee drive (and the push in the ankle's), against its maker's own words; writes bearing_edge.json. A second.
PUBLISHED, SKF, "Super-precision bearings", PUB BU/P1 13383/2 EN, March 2016 (SP): 71900 ACD/P4A, 10 x 22 x 6, C0 1.06 kN, inner shoulders d1 = 14 (product table); load along the shaft counts with Y0 = .38 at 25 degrees (page 191); at C0 the dent is about 1/10,000 of the ball's diameter, a safety of at least 2 "to protect the bearing from permanent deformation", and under very heavy load the contact's edge "should be checked" (page 36). 7000 ACD/P4A, 10 x 26 x 8: C0 1.6 kN.
PUBLISHED, SKF, "Rolling bearings", PUB BU/P1 17000/1 EN, 2018 (RB), page 106: 1.5 for peak loads where some lasting deformation is accepted, 2 where none is; low safety shows as friction peaks, vibration and shorter life.
ASSUMED: ball size, number of balls and groove (the sheet gives none of them, so a range); that a dent grows with the square of the load (textbook law, not opened). Nothing built, nobody asked the maker."""
import json,os
from math import *
H=os.path.dirname(os.path.abspath(__file__)); SP="https://cdn.skfmediahub.skf.com/api/public/0901d19680495562/pdf_preview_medium/0901d19680495562_pdf_preview_medium.pdf"; RB="https://cdn.skfmediahub.skf.com/api/public/0901d196802809de/pdf_preview_medium/0901d196802809de_pdf_preview_medium.pdf"
C0=1060.; Y0=.38; RATED=C0/Y0; PITCH=8.; SHOULDER=7.
def contact(Q,Rb,rg,al,s):
    """Hertz with the Hamrock-Brewe fits: pressure MPa, half length of the contact mm, approach mm; s 1: inner ring, -1: outer"""
    rx=1/(1/Rb+s*cos(al)/(PITCH-s*Rb*cos(al))); ry=1/(1/Rb-1/rg); k=1.0339*(ry/rx)**.636; e=1.0003+.5968*rx/ry; f=1.5277+.6023*log(ry/rx); R=1/(1/rx+1/ry); E=206000/(1-.09)
    a=(6*k*k*e*Q*R/(pi*E))**(1/3); return 1.5*Q*k/(pi*a*a),a,f*((4.5/(e*R))*(Q/(pi*k*E))**2)**(1/3)
def at(F,D,Z,fg):
    """F N along the shaft: contact angle, where the contact ends on the ball, where the inner ring's shoulder ends (degrees), pressure"""
    Rb=D/2; rg=D*fg; A=2*rg-D; al=radians(25)
    for _ in range(300): Q=F/(Z*sin(al)); p,a,d=contact(Q,Rb,rg,al,1); al=.8*al+.2*acos(min(1,A*cos(radians(25))/(A+d+contact(Q,Rb,rg,al,-1)[2])))
    return degrees(al),degrees(al+a/Rb),degrees(acos((PITCH-SHOULDER)/Rb)),p
def reaches(D,Z,fg):
    lo,hi=20.,9000.
    while hi-lo>2: m=(lo+hi)/2; r=at(m,D,Z,fg); lo,hi=(m,hi) if r[1]<r[2] else (lo,m)
    return lo
def dent(F,D=3.175): return D*1e-4*(F/RATED)**2
if __name__=="__main__":
    J=json.load(open(H+"/drivejoints.json")); W=J["loads"]; P=max(r["bearing_pull_most_N_soft_to_hard_damped"][1] for r in json.load(open(H+"/drivepull.json"))["rows"]); L=json.load(open(H+"/drive.json"))["knee_pull"]["N"]
    cases=dict(level_walking_100kg=L["level_1.6"],stairs_100kg=L["stair_up"],own_stumble_100kg_mean_of_the_published_trips=round(W["pull_stumble"]),limit_the_program_must_hold=J["knee_capacity"]["pull_limit_N"],hardest_computed_trip=P,most_the_motor_can_pull=3204,motor_turning_the_wrong_way=5406)
    E={f"ball {D} x {Z}, groove {fg}":round(reaches(D,Z,fg)) for D,Z in((3.175,11),(2.778,11),(2.778,12)) for fg in(.515,.52,.53)}
    o=dict(about=__doc__,links=dict(SP=SP,RB=RB),rated_along_the_shaft_N=round(RATED),maker_asks_for=2,cases={k:dict(N=round(F),safety=round(RATED/F,2),dent_mm=round(dent(F),5)) for k,F in cases.items()},contact_reaches_the_shoulders_edge_at_N=E,larger_one=dict(size="7000 ACD/P4A, 10 x 26 x 8",along_the_shaft_N=round(1600/.38),drawn=False,needs="4 mm more in the neck's bore and 2 mm in length"))
    json.dump(o,open(H+"/bearing_edge.json","w"),indent=1); print("rated",o["rated_along_the_shaft_N"],"N; larger",o["larger_one"]["along_the_shaft_N"]); [print(f"{k:50s}{v['N']:6d} N  {v['safety']:5.2f}  dent {v['dent_mm']:.5f} mm") for k,v in o["cases"].items()]; print("edge:",E)
