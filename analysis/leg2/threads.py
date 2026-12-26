"""python analysis/leg2/threads.py     what each short thread of the drives carries, and when it strips.
Engaged whole thread: measured on the solids by making/thread_wall.py. Pull: the larger of tightening (torque / (.2 d), torque from order/*.json) and the working load. Strip: half of the thread's cylinder shears, .58 of yield.
Yields as in drivejoints.py, assumed: 480 MPa for 7075-T6, 700 hardened steel; brake body 250 (soft magnet iron, assumed); screw class 12.9 at the neck 1100 MPa. Hand forces are assumed.
Worst: wrench 6 % too high and friction low (.15 for .2), against the smaller of strip and screw yield. Both spreads are assumed, no standard opened. Service: working load alone."""
import json,os,re,subprocess,sys; from math import pi
H=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0,H+"/analysis/leg2"); import drivejoints as DJ
AL,ST,FE=DJ.AL,DJ.ST,250.; tq={}
for m in("kdrive","adrive","spring"):
    for q in json.load(open(f"{H}/order/{m}.json"))["steps"]:
        for a in q.get("add") or []:
            if q.get("torque_Nm"): tq[re.sub(r"\[.*","",a)]=q["torque_Nm"]
L={}
for l in subprocess.run([sys.executable,H+"/making/thread_wall.py","kdrive","adrive","spring"],capture_output=True,text=True).stdout.splitlines():
    g=re.match(r"(\S+)\[\d+\] \| (\S+)\[\d+\]\s+M([\d.]+).*whole ([\d.]+) d",l)
    if g: k=(g[1],g[2]); d=float(g[3]); L[k]=(d,min(float(g[4])*d,L.get(k,(d,9e9))[1]))
J=DJ.knee()[2]; push,pull=J["push_stumble"],J["pull_stumble"]
# working pull on one screw in N, and why
W={("kdrive/can","kdrive/bracket_screw"):(50*9/4.3,"a cable torn at with 50 N, 9 mm above the foot, foot 4.3 mm beside the screw"),("kdrive/can","kdrive/brake_bracket_screw"):(50*9/6.5/2,"the same pull on two screws; this bracket holds the brake's plug, no torque"),
 ("kdrive/can","kdrive/release_stop_screw"):(100*4.2/3+0.,"the sheath of the release cable pushes with 100 N, 4.2 mm above the wall"),("adrive/end_cap","adrive/cap_screw"):(300/6*2,"a knock of 300 N on the cap, twice its share on one screw"),
 ("adrive/housing","adrive/trunnion_screw"):(0,"only keeps the pin in; the leg's side push presses the pin in, against its shoulder"),("adrive/housing","adrive/bearing_nut"):(pull,"the whole pull of a stumble, taken from the knee, more than the ankle has"),("spring/push_tube","spring/cell_body"):(push,"the whole push of the knee's stumble, more than the ankle has"),("spring/push_tube","spring/nut_ring"):(pull,"the same pull")}
out=[]
def row(a,b,d,l,Y,load,why):
    F=tq.get(b,0)*1000/(.2*d); As=pi*(d-1.23*({1.6:.35,2:.4,2.5:.45,3:.5}.get(d,.75)))**2/4; s=pi*.93*d*l*.5*.58*Y; w=max(F,load); out.append(dict(holds=a,screw=b,d=d,whole_mm=round(l,2),torque_Nm=tq.get(b),tightened_N=round(F),load_N=round(load),load=why,strips_at_N=round(s),screw_yields_at_N=round(As*1100) if d<5 else None,SF=round(min(s,As*1100 if d<5 else 9e9)/w,2) if w else None,SF_worst_tightening=round(min(s,As*1100 if d<5 else 9e9)/(F*1.06*.2/.15),2) if F else None,SF_service=round(min(s,As*1100 if d<5 else 9e9)/load,1) if load else None))
for (a,b),(d,l) in L.items():
    Y=FE if "brake_body" in a else ST if a.startswith("spring") else AL; w=W.get((a,b),(0,"tightening only")); row(a,b,d,l,Y,*w)
T=[j for j in DJ.knee()[0] if j["chain"]=="brake torque"]; b=T[0]
row("kdrive/brake_body","kdrive/brake_mount",2.5,4.1,FE,0,"the brake's torque: these six carry it, in shear, %.0f of %.0f N each at a stumble (safety %s). Length from the drawing, 24.95 to 20.85"%(b["load"],b["takes"],b["SF"]))
row("kdrive/brake_plate","kdrive/brake_screw",3.,3.,FE,330/3,"the brake's six springs push the plates apart with 330 N. Length from the drawing, -29.3 to -26.3")
for r in sorted(out,key=lambda r:r["SF"] or 99): print(f"{r['SF'] or 0:6.2f} worst tightening {r['SF_worst_tightening']}, service {r['SF_service']}  {r['holds']} | {r['screw']}  M{r['d']:g}, {r['whole_mm']} mm whole; tightened {r['tightened_N']} N, load {r['load_N']} N; strips at {r['strips_at_N']}, screw yields at {r['screw_yields_at_N']}; {r['load']}")
# ankle drive's two trunnion pins: they, not their screws, carry the drive. d 8 in the ear from 19.7 to 26.5, ball ring at 30.7; a pin without its screw can creep .7 mm out, to the frame's cap
pin=[]
for case,F in(("hard trip, 100 kg",3900.),("every step",2300.)):
    for what,out_ in(("screw tight",0.),("screw gone, pin crept to the cap",.7)):
        l=26.5-19.7-out_; e=30.7-(26.5-l/2); p=F/2/(8*l)*(1+6*e/l); pin.append(dict(case=case,state=what,on_one_pin_N=F/2,pressure_in_the_ear_MPa=round(p),takes_MPa=AL,SF=round(AL/p,2))); print("ankle trunnion pin:",pin[-1])
json.dump(dict(threads=out,ankle_trunnion_pins=pin),open(H+"/analysis/leg2/threads.json","w"),indent=1)
