"""Which small axial fan carries the leg's air, and at what part of its speed.   python analysis/leg2/fans.py -> fans.json
Areas: the frame owner's 14 stations, narrow end and wide end. Fan numbers: maker's product page or sellers, as quoted by a search; none opened here. Straight line between free flow and closed pressure; axial fans sag in the middle, so the second column takes 0.7 of it.
Laws of similar fans: flow ~ speed, pressure ~ speed squared, watts ~ speed cubed, noise 50 log speed; the real electronics keep some tenths of a watt."""
import json,math
from pathlib import Path
from air_ways import ribs,RHO
from blower import flat
ST=[("cowl rim",2.7,7.3,1.5),("beside the clamp",7.4,7.4,.5),("under the boot",4,6,1.5),("past the ankle",3.7,6.5,1.5),("up the front",4,5.4,1.),("back over the drive",11,23,1.),("guards and hollow",12,20,1.5),("fan chamber",16,16,1.),("slot at the knee",6,6,1.5)]   # cm2 narrow, wide; loss in dynamic heads, assumed
FANS={"San Ace 40, 9GA0412P7G001, 40x40x15":(13100,.36,192,2.04,42,"40,000 h at 60 C"),"San Ace 40, 9GA0412P6G001, 40x40x20":(16000,.42,318,2.76,47,"40,000 h at 60 C"),"San Ace 40, 9GAX0412P3K001, 40x40x28":(22000,.81,800,11.04,61,"30,000 h, sister model"),"San Ace 40W splash proof, 9WL04..P3J001, 40x40x28, IP68":(17500,.63,401,6.24,51,"not found"),"San Ace 36, 9HV3612P3K001, 36x36x28":(32500,.719,1400,21,67,"30,000 h")}
def way(Q,wide,fins=True,filt=True):
    p=sum(k*.5*RHO*(Q/((b if wide else a)*1e-4))**2 for _,a,b,k in ST); return dict(stations=p,filter=25*Q/.003 if filt else 0.,fins=ribs(Q,.060,.125,9,4.)[1] if fins else 0.)
def speed(f,Q,P,k=1.):
    n,q,p,*_=f; q/=60; a,b=.02,3.
    for _ in range(60): s=(a+b)/2; a,b=(a,s) if k*s*s*p*(1-Q/(q*s))>=P and Q<q*s else (s,b)
    return b
def main():
    o=dict(way={},fans={})
    for Q in(1.,1.3,1.6): o["way"][f"{Q} l/s"]={n:{k:round(v) for k,v in w.items()}|dict(all=round(sum(w.values()))) for n,w in(("narrow",way(Q/1e3,False)),("wide",way(Q/1e3,True)))}
    for nm,f in FANS.items():
        o["fans"][nm]={}
        for n,wide in(("wide",True),("narrow",False)):
            P=sum(way(1.3e-3,wide).values())
            for lab,k in(("line",1.),("x 0.7",.7)): s=speed(f,1.3e-3,P,k); o["fans"][nm][f"{n}, {lab}"]=dict(Pa=round(P),speed_part=round(s,2),rpm=round(f[0]*s,-2),W=round(f[3]*s**3,2),dBA=round(f[4]+50*math.log10(s)))
    Path(__file__).with_name("fans.json").write_text(json.dumps(o,indent=1)); print(json.dumps(o).replace('}, "','},\n "'))
if __name__=="__main__": main()
