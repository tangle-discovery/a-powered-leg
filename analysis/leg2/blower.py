"""One blower for the leg: what the air way costs and what small blowers can push through it.   python analysis/leg2/blower.py -> blower.json, a second
Way: slot at the ankle, dust filter, back of the shin field, then either straight out ("field_only") or up behind the two frame guards ("whole"): 50 Pa at 2 l/s and 100 at 3 for that part, given by the lead for ducts 49 to 62 mm wide. Ways and sizes assumed; nothing drawn. Blowers: free flow and closed pressure as quoted in search results of sellers' and makers' pages; NO sheet could be opened here.
Between the two points a straight line is taken; a real curve usually has a saddle and lies lower in the middle."""
import json,math
from pathlib import Path
RHO,MU,CP=1.13,1.9e-5,1007.
GUARD=lambda Q:50*(Q/.002)**1.71                    # Pa behind both guards, through the lead's two points
FIELD=dict(b=.006,w=.055,l=.125,fins=True)          # way behind the field
def flat(Q,b,w,l,**k):
    v=Q/(b*w); Dh=2*b*w/(b+w); Re=RHO*v*Dh/MU; f=96/Re if Re<2300 else max(96/Re,.316*Re**-.25); return f*l/Dh*.5*RHO*v*v,v,Re
def way(Q,frame=True):
    """Pa at Q m3/s: filter as 25 Pa at 3 l/s and linear (assumed, clean), slot 6 cm2, field, turns, gaps, outlet"""
    p=25*Q/.003+1.5*.5*RHO*(Q/6e-4)**2+flat(Q,**FIELD)[0]+1.5*.5*RHO*flat(Q,**FIELD)[1]**2
    if frame: p+=GUARD(Q)
    return p
BLOWERS={"40 x 40 x 20, Same Sky CBM-4020B-160-367":(2.66,.19),"50 x 50 x 20, Delta BFB0512HHD":(5.8,.636),"two of 50 x 50 x 20 side by side":(11.6,.636),"75 x 75 x 30, Delta BFB0712H":(11.3,.48),"76 x 76 x 27, ebm-papst RL48-19/14":(16.5,.602),"97 x 33, splash proof, San Ace 9W1B":(38.5,2.168)}   # CFM free, inch of water closed
def meet(cfm,inch,frame):
    Q0,P0=cfm*4.719e-4,inch*249.1; a,b=0.,Q0
    for _ in range(50): m=(a+b)/2; a,b=(m,b) if P0*(1-m/Q0)>way(m,frame) else (a,m)
    return a
def main():
    o=dict(way_Pa={f"{q} l/s":dict(whole=round(way(q/1e3)),field_only=round(way(q/1e3,False))) for q in(.5,1.,1.5,2.,3.,4.)},blowers={})
    for k,(c,i) in BLOWERS.items():
        r=o["blowers"][k]=dict(free_l_s=round(c*.4719,2),closed_Pa=round(i*249.1))
        for nm,fr in(("whole",True),("field_only",False)): q=meet(c,i,fr); r[nm]=dict(l_s=round(q*1e3,2),Pa=round(way(q,fr)),carries_at_most_W_K=round(q*RHO*CP,2))
    json.dump(o,open(Path(__file__).with_name("blower.json"),"w"),indent=1); print(json.dumps(o,indent=0))
if __name__=="__main__": main()
