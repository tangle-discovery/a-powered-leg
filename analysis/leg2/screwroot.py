"""python analysis/leg2/screwroot.py     does the knee screw's thinner root hold? Buckling, bending with run-out, whirl, the crest between two turns, and how true balls and track must be. A few seconds. Writes screwroot.json.
Solid steel, E 206 GPa. ASSUMED: run-out .05 mm at the middle, notch factor 2 for the ground groove, yield 1500 MPa under the hard skin, fatigue amplitude 400 MPa. Length and speed from the solids and the strides."""
import json,os; from math import *; import numpy as np, contact as C
H=os.path.dirname(os.path.abspath(__file__)); E=206000.; RHO=7.85e-9
def bar(d): return pi*d**4/64,pi*d*d/4
def col(F,L,d,e,T):
    I,A=bar(d); Pc=pi**2*E*I/L**2; M=F*e/(1-F/Pc); s=F/A+M*d/2/I; t=16*T*1000/(pi*d**3); return dict(root_mm=d,free_length_mm=L,load_N=F,buckles_at_N=round(Pc),times=round(Pc/F,1),press_MPa=round(F/A),with_runout_MPa=round(s),twist_MPa=round(t),together_MPa=round(sqrt(s*s+3*t*t)),with_notch_2=round(2*sqrt(s*s+3*t*t)))
def whirl(L,d,k): I,A=bar(d); return round(k**2/(2*pi*L**2)*sqrt(E*I/(RHO*A))*60)           # rpm; k: pi on two bearings, 1.875 held at one end
o=dict(columns=[col(4252.,L,d,.05,3.0) for d in(10.6,9.6) for L in(108.,78.)],
 whirl_rpm={f"root {d}":dict(between_bearing_and_nut_108=whirl(108,d,pi),free_tail_behind_nut_at_120_degrees_90=whirl(90,d,1.875)) for d in(10.6,9.6)},top_rpm=dict(stairs=5711,motor_limit=12000))
rb,rg,r0=1.5875,1.69,6.48; q=rb*sin(pi/4); w=4-2*sqrt(rg**2-q**2); top=4-2*sqrt(rg**2-(r0-6)**2); pitch=3.225; Fa=594.5*sin(pi/4); h=q-(r0-6)
o["crest"]=dict(width_on_top_mm=round(top,2),width_at_contact_mm=round(w,2),worst_ball_push_N=round(Fa),shear_MPa=round(Fa/(pitch*w)),bending_MPa=round(6*Fa*h/(pitch*w*w)),ellipse_ends_from_groove_edge_degrees=round(45-degrees(asin((r0-6)/rg))-degrees(.566*(594.5/349.6)**(1/3)/rg),1),note="load taken over the pitch of one ball only")
F=4252.; z=np.linspace(110,116,18); T=[]
for s in(.0005,.001,.0015,.002,.0025,.003):
    a,_=C.screw(18,z,3.175,rg/3.175,r0,9.6,22.8,F,s); T.append(dict(error_um=1000*s,dents_at_N=round(F*(4200/a["with_size_errors_MPa"])**3),safety=round((4200/a["with_size_errors_MPa"])**3,2)))
o["trueness"]=dict(what="spread (one standard deviation) of ball and track together, from ball to ball over the 1.5 loaded turns",rows=T)
json.dump(o,open(H+"/screwroot.json","w"),indent=1); print(json.dumps(o,indent=0))
