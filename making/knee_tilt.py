"""python making/knee_tilt.py [mm ...]    What a knee bearing feels when the two side frames move against each other and the shaft no longer stands square in it. Computed; nothing built or measured.
Bearing 20 x 37 x 9 as in knee_bearing.py: 11 balls of 4.762 mm on a circle of 14.25 radius, grooves of 0.524 of the ball (assumed, the usual figure), room between ring and ball across the shaft 5 to 20 micrometres (usual class, from memory).
Every ball is a Hertz contact on both rings. The inner ring is pushed across and along the shaft and tilted; the shaft floats along, so it settles where no force along it is left. Rings round and stiff, seats too.
100 % is the ball force at which the maker's static rating C0 stands: 5 C0 / balls. Above it a dent stays that is deeper than a ten-thousandth of the ball."""
import os,sys,json,numpy as np
from math import *
from scipy.special import ellipk,ellipe
from scipy.optimize import brentq,minimize
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import knee_bearing as B
D,RM,Z,F=4.762,14.25,11,.524; A=(2*F-1)*D; Q0=5*B.C0/Z; EE=206000/(1-.3**2)
def stiff(s):
    """force of one ball on one ring for 1 mm of approach (force = k mm^1.5), Hertz; s: +1 inner, -1 outer ring"""
    g=D/2/RM; x=2*g/(1-s*g)*s; R=[1/D*(2+x)]; R.append(1/D*(2-1/F)); sm=sum(R); Fr=(R[0]-R[1])/sm
    f=lambda k:((k*k+1)*ellipe(1-1/k/k)-2*ellipk(1-1/k/k))/((k*k-1)*ellipe(1-1/k/k))-Fr
    k=brentq(f,1.01,60); e,K=ellipe(1-1/k/k),ellipk(1-1/k/k); return pi*k*EE*sqrt(2*e/(9*sm*K**3))/1.      # with 1/E' for two equal steels: 2/EE halves into the 2
k1,k2=stiff(1),stiff(-1); KN=(k1**(-2/3)+k2**(-2/3))**-1.5
def balls(Fr,tilt,gap,psi0=0.,across=0.,Fa=0.):
    """ball forces under Fr newton across the shaft with the ring tilted by `tilt` degrees; across: angle between the push and the direction of the tilt; Fa: push along the shaft, taken by this one bearing"""
    a=np.arange(Z)*2*pi/Z+psi0; th=radians(tilt); u0=A-gap/2; dx,dy=cos(across),sin(across)
    def q(v):
        r=u0+v[0]*np.cos(a)+v[1]*np.sin(a); z=v[2]+RM*th*np.cos(a); d=np.maximum(np.hypot(r,z)-A,0); return d
    W=lambda v:.4*KN*(q(v)**2.5).sum()-Fr*(v[0]*dx+v[1]*dy)-Fa*v[2]
    b=min((minimize(W,s,method="Nelder-Mead",options=dict(xatol=1e-6,fatol=1e-6,maxiter=6000,maxfev=6000)) for s in((.01*dx,.01*dy,0),(.03*dx,.03*dy,.02))),key=lambda o:o.fun); return KN*q(b.x)**1.5
def worst(Fr,tilt,gap): return max(balls(Fr,tilt,gap,p,c).max() for p in(0,pi/Z) for c in(0,pi/2,pi))
def mean(Fr,tilt,gap,Fa=0.):
    """the steady ball force that wears a turning ring out as fast as these do together (cube mean), the worst way round"""
    return max((balls(Fr,tilt,gap,p,c,Fa)**3).mean()**(1/3) for p in(0,pi/Z) for c in(0,pi/2,pi))
def life(*a): return (QC/mean(*a))**3            # million turns that 9 of 10 bearings reach; 1 at the maker's rating C (textbook: life falls with the cube)
QC=max((balls(B.C,0,0.,p)**3).mean()**(1/3) for p in(0,pi/Z))
RULE="""rule since 24 Dec, for the plain bearing in a fixed seat. Tilt: each seat against the line through both seats, the worse one.
Every step: under 0.22 degrees (0.3 mm over 79), unchanged. ISO line I once and stumble: hardest ball under 150 % of its rating, where it was 0.5 mm of movement before; the limit was changed because the closed frame tilts a third as much, so the ball-shaped tilting ring that was planned for the soft frame can be left out, and because such dents are too small to feel by hand (assumed, no source). ISO line II once and the 8.0 kN fall: under 250 %, what the maker allows a seldom moved ball bearing with lasting dents if the load is well known (SKF 17000 EN, table 7); the knee is checked afterwards. The 9.0 kN fall need only not break the bearing; the maker names no breaking load, so that is assumed.
Since the evening of 24 Dec each seat is reckoned with its own load and the true direction of its tilt; before, the larger load and the larger tilt were laid together in the worst direction, which no bearing sees. The limits stayed. The change came when the old sum stood on the limit, so both are kept: "old_sum" is the old way for line I once, "stay_under" the tilt of the right seat at which the new way reaches 150 % there.
Over 150 % at line I or clearly over 250 % in the 8.0 kN fall, the ring comes back."""
SEEN=dict(source="frame's owner, run F8, 24 Dec: closed section with arch B, one fine mesh (255,853 elements), everything glued; not final",      # tilt of each seat against the line through both, degrees about x and about z: [left, right]
 tilt={"ISO I once":[[.326,-.003],[.454,.311]],"ISO II once":[[.158,.097],[-.032,.11]],"stumble":[[.089,-.201],[.377,.042]],"fall 8.0 kN":[[.149,.242],[-.024,-.41]],"fall 8.0 kN, body 25 to the outside":[[.149,.242],[-.024,-.41]]},each_step_deg={"ISO I (once x 0.308)":.17,"push-off":.151})
_S=sin(radians(B.END)),cos(radians(B.END)); PUSH={"ISO I once":(B.iso(4480,*B.I),B.stop(),150),"ISO II once":(B.iso(4025,*B.II),B.stop(),250),"stumble":((B.V(-295,-374,-1960),B.V(-210000/1960,25,500)),B.drive(32),150),
 "fall 8.0 kN":((B.V(981.*3,0,0),B.K+B.V(-420*_S[0],-25,420*_S[1])),B.WEDGE,250),      # the seat loads are those the frame's solve put on its seats, so load and tilt of a row belong to one solve (compared with analysis/leg2/frame.py wrench(), equal to 1 N). There the body stands 25 to the inside in this case
 "fall 8.0 kN, body 25 to the outside":((B.V(981.*3,0,0),B.K+B.V(-420*_S[0],25,420*_S[1])),B.WEDGE,250)}      # loads turned over, tilt still that of the solved side: not solved
def seats(f,p,by):
    """what the left and the right seat give, x and z, in balance with the thigh's push and the stop or drive"""
    t,u=by; M=np.cross(p-B.K,f); q=-M[1]/np.cross(t-B.K,u)[1]; R=-(f+q*u); dz,dx=-M[0]/2/B.B,M[2]/2/B.B; o=[np.array([R[0]/2+k*dx,R[2]/2+k*dz]) for k in(1,-1)]
    m=M+np.cross(t-B.K,q*u)+sum(np.cross([0,k*B.B,0],[v[0],0,v[1]]) for k,v in zip((1,-1),o)); assert np.abs(m).max()<1e-3*max(1,np.abs(M).max()); return o
def judge(seen=SEEN,only=None):
    """each seat with its own tilt, its own load and the true angle between the two; the whole sideways push on the right bearing, either way; the room in the bearing 5 or 20 micrometres, the balls standing as badly as they can"""
    o=[]
    for n,((f,p),by,top) in PUSH.items():
        if only and n not in only: continue
        for side,t,R in zip(("left","right"),seen["tilt"][n],seats(f,p,by)):
            t=np.radians(t); st=np.array([t[1],-t[0]]); ac=atan2(R[0]*st[1]-R[1]*st[0],R@st); F=hypot(*R); d=degrees(hypot(*t)); y=abs(f[1]) if side=="right" else 0.      # a ring tilted by (wx, wz) moves its point (x, z) along y by wz x - wx z: steepest along (wz, -wx)
            def hard(F,d,y): return round(100*max(balls(F,d,g,ps,ac,sg*y).max() for g in(.02,.005) for ps in(0,pi/2/Z,pi/Z) for sg in(1,-1))/Q0)
            w=hard(F,d,y); o.append(dict(case=n,seat=side,load_N=round(F),tilt_deg=round(d,3),percent=w,limit=top,met=w<top))
            if n.startswith("fall"): o.append(dict(case=n.replace("8.0","9.0"),seat=side,load_N=round(F*1.125),tilt_deg=round(d*1.125,3),percent=hard(F*1.125,d*1.125,y*1.125),limit="must not break; no breaking load known, assumed"))
    for n,t in seen["each_step_deg"].items(): o.append(dict(case=n+", each step",tilt_deg=t,limit_deg=.22,met=t<.22))
    return o
if __name__=="__main__":
    print(f"one ball between both rings: {KN:.0f} N/mm^1.5 ({k1:.0f} inner, {k2:.0f} outer); C0 stands at {Q0:.0f} N on the hardest ball; the program gives {balls(B.C0,0,.0).max():.0f} N with no room")
    free={g:round(degrees(sqrt(A*A-(A-g/2)**2)/RM),3) for g in(.005,.02)}; print("tilts freely up to, degrees each way:",free,"in minutes of arc",{k:round(v*60,1) for k,v in free.items()})
    out=dict(note=__doc__.split("\n")[0],free_deg=free,C0_ball_N=round(Q0),table=[]); mm=[float(x) for x in sys.argv[1:]] or [0,.1,.25,.5,1.,2.]
    for n,Fr in(("level walking",B.CASES["level walking 1.25 m/s, 100 kg: 56 Nm at 20 deg"][1]),("line I, each step",B.CASES["ISO 10328 line I, each step, 1380 N, knee on its stop"][1]),("line I, once",B.CASES["ISO 10328 line I, once, 4480 N, on its stop"][1]),("fall x3",[v for k,v in B.CASES.items() if k.startswith("fall")][0][1])):
        for d in mm:
            t=degrees(d/(2*B.B)); w=[worst(Fr,t,g) for g in(.02,.005)]; out["table"].append(dict(case=n,radial_N=round(Fr),frames_apart_mm=d,tilt_deg=round(t,3),hardest_ball_N=[round(x) for x in w],percent_of_C0=[round(100*x/Q0) for x in w])); print(out["table"][-1],flush=True)
    out["life"]=[]
    print("life: million turns of the knee for 9 of 10 bearings; five million steps are at most 2.1 million turns (150 degrees of travel a step, all of it counted as loaded)")
    for n,key in(("level walking","level walking"),("stairs up","stairs up"),("line I, each step","ISO 10328 line I, each step")):
        q=[v for k,v in B.CASES.items() if k.startswith(key)][0]
        for t in(0,.1,.17,.22,.3,.36,.5,.75,1.):
            w=[life(q[1],t,g,q[3]) for g in(.02,.005)]; out["life"].append(dict(case=n,radial_N=round(q[1]),along_shaft_N=round(q[3]),tilt_deg=t,million_turns=[round(float(x),1) for x in w],five_million_steps=bool(min(w)>=2.1))); print(out["life"][-1],flush=True)
    out["rule"]=RULE; out["seen"]=SEEN; out["judged"]=judge(); [print(q) for q in out["judged"]]
    (f_,p_),by_,_=PUSH["ISO I once"]; R_=seats(f_,p_,by_)[1]; t_=SEEN["tilt"]["ISO I once"][1]; d_=hypot(*t_); one=lambda d:next(q["percent"] for q in judge(dict(tilt={"ISO I once":[[0,0],[t_[0]*d/d_,t_[1]*d/d_]]},each_step_deg={}),only=("ISO I once",)) if q["seat"]=="right")
    out["old_sum"]=dict(case="ISO I once",way="larger load, larger tilt, worst direction between them, sideways push one way",percent_by_tilt_deg={d:round(100*max(balls(hypot(*R_),d,g,q,c,824.).max() for g in(.02,.005) for q in(0,pi/Z) for c in(0,pi/2,pi))/Q0) for d in(.51,.54,round(d_,2))}); out["stay_under"]=dict(case="ISO I once",right_seat_percent_by_tilt_deg={d:one(d) for d in(.5,.55,.57,.59,.61,.65,.7)},limit=150); print(out["old_sum"],out["stay_under"])
    json.dump(out,open(os.path.splitext(os.path.abspath(__file__))[0]+".json","w"),indent=1)
