"""python analysis/leg2/flextest.py     the bending test of the two flat ribbons, so that a workshop can run it: motion, current, numbers, how a broken layer shows, what counts as passed. A second; writes flextest.json
Nobody has run it. Radii, angles and strains: the loom's owner's drawing; strides a year and the shape of the scatter: assumed. The test may turn "new every year" into "new every third year"; until it is run the year stands."""
import json,os; from math import *
H=os.path.dirname(os.path.abspath(__file__)); YEAR=1.5e6; WANT=3; OVER=3; N=8; SHAPE=2.; HZ=10; AMP=14.0; LAYERS=6; PH=3
steps=YEAR*WANT*OVER; whole=100*365*WANT*OVER; every=round(steps/whole)
rel=exp(log(1-.9)/(N*OVER**SHAPE)); days=steps/HZ/86400+whole/2/86400       # a whole bend runs at 2 a second
one=AMP/LAYERS; ohm=lambda mm,T:1.72e-8*(1+.0039*(T-20))*mm*1e-3/(.018e-3*6.6e-3)
J=dict(
 knee=dict(ring_radius_start_end_mm=[16.3,20.5],arc_deg=203,free_length_drawn_mm=65.3,step_deg=6.1,whole_deg=9.1,tilt_deg=.51,strain_pct=dict(step=.013,whole=.018,tilt_adds_at_most=.0005)),
 ankle=dict(ring_radius_start_end_mm=[15.,18.],arc_deg=115,free_length_drawn_mm=33.3,step_deg=2.0,whole_deg=3.7,tilt_deg=.17,end_turned_flatter_deg=12,strain_pct=dict(step=.027,whole=.044,tilt_adds_at_most=.0032)))
for j in J.values():
    L=radians(j["arc_deg"])*sum(j["ring_radius_start_end_mm"])/2; j["free_length_mm"]=round(L); j["one_layer_at_80C_mOhm"]=round(ohm(L,80)*1e3,1); j["volts_over_one_layer_mV"]=round(one*ohm(L,80)*1e3,1)
out=dict(about=__doc__.split("Nobody")[0].strip(),state="written, never run; nothing was built",question="Do all 18 copper layers of each ribbon last three years in the leg?",
 joints=J,
 sample=dict(what="the ribbon as it goes into the leg, same maker, same foil and film, half of the samples from a second lot; clamped in the leg's own two blocks with the leg's own bars and screws. Only one thing differs: the layers are not bolted together at the lugs, each of the 18 ends in its own terminal",
   each_joint=dict(at_the_leg_s_angle=N,at_three_times_the_angle=4),made="threaded round the ring with the pulling sleeve and pressed round both noses exactly as in the service, because that may hurt it more than walking"),
 rig=dict(motion="one block stands on a plate, the other on an arm that turns about the ring's middle; a motor with a crank gives a smooth to and fro. Angle measured at the arm, within .1 degree",
   tilt="the arm's axis stands tilted by the frame's largest tilt, all the time: harder than in the leg, where it comes once in a stumble",twist="none on purpose; the tilt twists the ribbon a little, as in the leg",
   per_second=HZ,whole_bends="after every %d steps one bend through the whole travel, 2 a second"%every,air="80 C, still air, in an oven: the frame's temperature with trousers over it in heat.py",dust="none; the run in the leg is not part of this test"),
 current=dict(A_in_each_layer=round(one,2),how="direct current, all 18 layers one behind the other, so that every layer carries the same: %.1f A a phase, which the leg only sees at the peak of a stair step at 110 kg"%AMP,harder_than_the_leg="twice the heat of a sine with that peak",source_of_the_14_A="loom's owner, computed"),
 count=dict(strides_a_year=YEAR,years=WANT,times=OVER,steps=steps,whole_bends=whole,days_running=round(days,1),note="steady running, stops not counted. All samples of one joint can sit on one arm"),
 broken_layer=dict(measure="two thin leads of its own at each layer's ends, voltage over each layer WHILE it moves, 1000 readings a second, the largest and mean of every 1000 bends kept",
   why_moving="a foil that is cracked almost right across closes again when it lies still and then hardly shows",source=dict(link="https://ntrs.nasa.gov/citations/20210023847",what="Analysis of a Dynamic Flexed Flat Cable Harness; the finding as the loom's owner read it there",opened_by="loom's owner; here only its entry was opened"),
   warmth="each layer is compared with the middle value of its 17 neighbours, so warm air does not look like a crack",look=">2 % above its neighbours: note it, take a reading every bend",broken=">10 % above its neighbours at any moment of a bend, or the current stops",then="the layer is bridged, the count noted, the sample runs on: how fast the second and third follow tells what a torn layer means in the leg",
   film="before, once a day standing, and after: 500 V between the phases, at least 100 MOhm; the moving film can rub through before copper breaks",after="two samples of each joint cut and looked at under a microscope: at both clamps' edges and in the middle of the ring"),
 rule=dict(passed="no broken layer and no film fault in any of the %d samples of BOTH joints at %.1f million steps: new ribbons every third year"%(N,steps/1e6),failed="interval = steps of the FIRST broken layer divided by %d and by the strides of a year, rounded down to half years; below half a year the ribbon must be drawn anew"%OVER,
   says="%d of %d whole at %d times the life means: at least %.0f of 100 ribbons last three years, said with 90 %% certainty, if lives scatter as assumed (Weibull shape %g)"%(N,N,OVER,100*rel,SHAPE),
   three_times_the_angle="run until a layer breaks, or to the same count. Shows WHERE it breaks and how far away that is; without a single broken layer nobody knows the margin"),
 not_tested=["sweat and grease on the film","a ribbon pinched by a wrong hand","knocks","wearers who walk more than %.1f million strides a year"%(YEAR/1e6)],assumed=["strides a year","Weibull shape","%d times"%OVER,"14 A on both joints","limits of 2 and 10 %"])
if __name__=="__main__":
    json.dump(out,open(H+"/flextest.json","w"),indent=1); print(out["rule"]["says"]); print(out["count"]); print({k:(v["free_length_mm"],v["one_layer_at_80C_mOhm"],v["volts_over_one_layer_mV"]) for k,v in J.items()},out["rig"]["whole_bends"],out["current"]["A_in_each_layer"])
