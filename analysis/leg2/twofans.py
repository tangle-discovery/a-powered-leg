"""Two fans side by side, each into the duct behind its own guard; and what is left when one dies.   python analysis/leg2/twofans.py -> twofans.json
Asked: 0.65 l/s each at 85 Pa. Shared way before the fans 51 Pa at 1.3 l/s, each fan's own duct behind it 34 Pa at 0.65 (24 behind the guard by the lead's points, 10 for turns and outlet, assumed); both grow with the flow to the power 1.75.
Dead fan: its duct draws outside air backwards. Its standing rotor counts as K heads in 8 cm2; K 5 to 20 assumed. Fan curves: straight lines from quoted free flow and closed pressure, x 0.7 (axial fans sag); full speed allowed after a death."""
import json
from pathlib import Path
from fans import FANS,speed,RHO
from air_ways import ribs,take
import shin_field as S
F=dict(FANS); up=lambda Q:51*(Q/1.3e-3)**1.75; own=lambda Q:34*(Q/.65e-3)**1.75
def left(f,s,k,K):
    """air through the boards [m3/s] with one fan turning at s; K None: a flap closes the dead side"""
    n,q0,p0,*_=f; q0/=60
    def back(p):
        if K is None: return 0.
        a,b=0.,5e-3
        for _ in range(60): m=(a+b)/2; a,b=(m,b) if own(m)+K*.5*RHO*(m/8e-4)**2<p else (a,m)
        return a
    a,b=0.,q0*s
    for _ in range(60):
        m=(a+b)/2; p=up(m); Q=m+back(p); a,b=(m,b) if Q<q0*s and k*s*s*p0*(1-Q/(q0*s))>p+own(Q) else (a,m)
    return a
def main():
    o={}
    for nm in list(F)[:3]:
        f=F[nm]; r=o[nm]={}
        for lab,k in(("line",1.),("x 0.7",.7)):
            s=speed(f,.65e-3,85.,k); r[lab]=dict(both=dict(speed_part=round(s,2),rpm=round(f[0]*s,-2),W_two=round(2*f[3]*s**3,1),dBA_two=round(f[4]+50*__import__("math").log10(s)+3)),one_dead={g+(", full speed" if v==1. else ", same speed"):round(left(f,v,k,K)*1e3,2) for g,K in(("flap",None),("rotor K 5",5.),("rotor K 20",20.)) for v in(s,1.)})
        print(nm,json.dumps(r),flush=True)
    L=S.loads(80); o["boards at 35 C, pitch 3"]={}
    for q in(.7,.85,1.,1.3): w=take(q/1e3,ribs(q/1e3,.054,.046,8.,3.)[0]); r=S.run(L,82,.006,35,True,fan=w-.054); o["boards at 35 C, pitch 3"][str(q)]=dict(W_K=round(w,2),**{k:r[k] for k in("level","floors_3","floors_10")}); print(q,o["boards at 35 C, pitch 3"][str(q)],flush=True)
    Path(__file__).with_name("twofans.json").write_text(json.dumps(o,indent=1))
if __name__=="__main__": main()
