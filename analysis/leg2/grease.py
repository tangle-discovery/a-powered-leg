"""python analysis/leg2/grease.py     grease of the drives: how far and how often the screws turn, what makers say about regreasing, how much goes in, how the needle gets there. Half a minute; writes grease.json
Gait of analysis/gait (level_1.25, stairs), today's layout, no loss of grease measured by anybody. 1.5 million strides a year: assumed, a busy wearer."""
import sys,os,json,numpy as np,manifold3d as m3
from math import *
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import swing as S; L=S.L
G=json.load(open(H+"/../gait/gait.json"))["cases"]; YEAR=1.5e6; LEAD=4.
def ln(T,E,ax,d): a=radians(d); x,z=E[0]-ax[0],E[1]-ax[1]; return hypot(ax[0]+x*cos(a)+z*sin(a)-T[0],ax[1]-x*sin(a)+z*cos(a)-T[1])
J=dict(knee=(L.K_TRUN,L.K_EYE,L.KNEE["axis"],-1),ankle=(L.A_TRUN,L.A_EYE,L.ANKLE["axis"],-1)); out=dict(about=__doc__,strides_a_year=YEAR,travel={})
for j,(T,E,ax,s) in J.items():
    o={}
    for c in("level_0.8","level_1.25","stair_up"):
        q=[ln(T,E,ax,s*x) for x in G[c][j+"_deg"]]; t=sum(abs(np.diff(q)))+abs(q[-1]-q[0]); o[c]=dict(stroke_mm=round(max(q)-min(q),1),mm_a_stride=round(t,1),turns_a_stride=round(t/LEAD,1))
    t=o["level_1.25"]; o["a_year"]=dict(km=round(t["mm_a_stride"]*YEAR/1e6),million_turns=round(t["turns_a_stride"]*YEAR/1e6)); out["travel"][j]=o
n0=ln(*J["knee"][:3],0); k=next(d/100 for d in range(0,2000) if n0-ln(*J["knee"][:3],-d/100)>=2.3); out["knee_bent_for_the_needle_deg"]=round(k,1)
S.load(["kdrive","adrive","spring"])
def room(mod,nut,screw,s0,s1,r):
    """empty room inside the nut, between its two wipers"""
    M={i:S.man_of((mod,i)) for i in(nut,screw)}; t={k:tr for k,n,tr,g in S.P if k[0]==mod}; q=np.array(t[(mod,nut)]); B=m3.Manifold.cylinder(s1-s0,r,r,96).translate((0,0,s0)); v=B-M[nut]-M[screw]
    inv=np.c_[q[:,:3].T,-q[:,:3].T@q[:,3]]
    for k,n,tr,g in S.P:
        if k[0]==mod and k[1] in("ball","ball_return","return_tube","return_insert"): v=v-S.man_of(k).transform(S.mul(inv,tr))
    return v.volume()/1000
rk,ra=room("kdrive","nut","screw",108.1,118.7,8.6),room("adrive","ball_nut","screw",16.3,41.8,6.8)
out["dose"]=dict(rule="a third of the free room in the nut when new; a third of that again when the old grease is still clean",free_ml=dict(knee=round(rk,2),ankle=round(ra,2)),first_ml=dict(knee=round(rk/3,2),ankle=round(ra/3,2)),yearly_ml=dict(knee=round(rk/9,2),ankle=round(ra/9,2)),bearings_ml=.1,bearings_note="assumed; too much only makes them warm for an hour")
SK="https://www.skf.com/skf/campaign/mechatronicsin/media/4351_EN.pdf"; NS="https://www.nsk.com/content/dam/nsk/common/catalogs/ctrgPdf/bearings/e3317.pdf"; EV="https://cdn.skfmediahub.skf.com/api/public/0901d1968033a3ee/pdf_preview_medium/0901d1968033a3ee_pdf_preview_medium.pdf"
hours=YEAR*1.1/3600
out["makers"]=[dict(who="NSK, greases for ball screws and guides, page 9",says="check every 3 to 6 months, new grease usually once a year; machines that travel more than 3,000 km a year every 3,000 km",ours="%d and %d km a year: the year counts"%(out["travel"]["knee"]["a_year"]["km"],out["travel"]["ankle"]["a_year"]["km"]),link=NS),
 dict(who="SKF, roller screws 4351, pages 13 and 14",says="first new grease after about 50,000 turns under load, to take out what running-in rubbed off; afterwards by the look of a sample; no figure for later. A third of the free room; little and often",ours="50,000 turns are %d strides of the knee: done on the bench before the drive goes into the leg"%(50000/out["travel"]["knee"]["level_1.25"]["turns_a_stride"]),note="written for roller screws; taken over for ball screws by us",link=SK),
 dict(who="SKF, Evolution 2/04, diagram 1",says="ball bearings, turning speed times middle diameter up to 100,000: about 11,000 hours at 100 C for nine in ten, light load; a fifth of that at C/P 4; 99 in 100 last 1/2.7 of it; halved for every 15 degrees more",ours="some %d hours of walking a year; %d hours at that heat and load for 99 in 100. Not said for needle thrust bearings"%(hours,11000*.2/2.7),link=EV),
 dict(who="Kluber and Steinmeyer, seen only as lines of a search, their pages blocked",says="Kluber: every 500,000 turns or 6 months, up to 70 C; Steinmeyer: two to four times a year by the kind of wiper",ours="NOT OPENED, so it decides nothing; but if the 500,000 turns hold here, the knee would want grease every %d strides, within days. This contradiction is open"%(5e5/out["travel"]["knee"]["level_1.25"]["turns_a_stride"]),link=None)]
out["short_strokes"]=dict(knee="stroke %.0f mm, nut's track 6 mm long: every ball goes round through the return tube, grease moves"%out["travel"]["knee"]["level_1.25"]["stroke_mm"],ankle="stroke %.0f mm, nut 28 long, three closed rows of one turn: the balls go round about %d times in a stroke (they run at half the screw's speed), but the nut never leaves the stretch it has greased, so nothing fresh comes in by itself. The needle matters more here"%(out["travel"]["ankle"]["level_1.25"]["stroke_mm"],out["travel"]["ankle"]["level_1.25"]["stroke_mm"]/8),limit="no maker's sheet for short strokes could be opened")
out["interval"]=dict(first="after 50,000 turns on the bench",then="every 6 months while nobody has looked at used grease from this leg; every 12 when two samples in a row come out clean",kind="chosen by us between the makers' figures",where="calf cover and rear wall off, needle straight from the rear or, at the ankle's nut, from the rear and right; the drive stays in",still_shut="kdrive and adrive thrust discs on the trunnions: they come out with the drive; ball bearing at the motor's far end: shielded, greased by its maker")
# ---- not the grease but the steel sets the year in which a drive comes out
AN=json.load(open(H+"/ankle.json"))["designs"]["ball 10x4 | A from -2"]["life"]; A1=.62       # share of the L10 life after which only one screw in 20 has pitted: usual factor, from memory
kC=4500*(3.175/2.381)**1.8*(18/12.6/3)**.86                                          # knee's nut from the ankle's printed rating: ball size to the 1.8, turns under load to the .86; same balls a turn
def fm(c,kg):
    q=np.array([ln(*J["knee"][:3],-x) for x in G[c]["knee_deg"]]); d=np.array(G[c]["knee_deg"]); arm=np.array([abs(ln(*J["knee"][:3],-x+.5)-ln(*J["knee"][:3],-x-.5))*180/pi for x in d]); F=np.abs(np.array(G[c]["knee_Nm_per_kg"]))*kg*1000/arm; w=np.abs(np.gradient(q)); return float((np.sum(F**3*w)/np.sum(w))**(1/3)),(np.sum(np.abs(np.diff(q)))+abs(q[-1]-q[0]))/LEAD
o={}
for kg in(60,70,80,100):
    if str(kg) in AN: La=AN[str(kg)]["million_strides"]
    else: La=round((4500/((AN["60"]["cubic_mean_N"]+AN["80"]["cubic_mean_N"])/2))**3/14.5,1)
    F1,n1=fm("level_1.25",kg); F2,n2=fm("stair_up",kg); STAIR=100*365; dmg=((YEAR-STAIR)*n1*F1**3+STAIR*n2*F2**3)/(kC**3*1e6)
    o[kg]=dict(ankle=dict(million_strides_L10=La,years_L10=round(La*1e6/YEAR,1),out_after_years=round(A1*La*1e6/YEAR,1)),knee=dict(years_L10=round(1/dmg,1),out_after_years=round(A1/dmg,1)))
out["screw_life"]=dict(by_kg=o,means="out_after_years: one screw in 20 has pitted by then; at that time the drive comes out for a new screw and nut, whatever the grease",knee_rating_N=round(kC),knee_note="our own nut: rating scaled from the printed 4,500 N of the ankle's screw; 100 stairs a day counted, stumbles not",ankle_note="helper spring as drawn, lasting; from ankle.json",signs="rough or clicking when turned by hand, steel glitter in the grease sample: out at once")
json.dump(out,open(H+"/grease.json","w"),indent=1)
if __name__=="__main__": print(json.dumps({k:out[k] for k in("screw_life","dose")},indent=0)); print([m["ours"] for m in out["makers"]])
